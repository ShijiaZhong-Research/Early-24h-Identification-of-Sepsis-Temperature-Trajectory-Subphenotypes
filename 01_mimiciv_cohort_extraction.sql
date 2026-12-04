

BEGIN;

DROP TABLE IF EXISTS mimiciv_derived.nontempvar_cohort_flow;
DROP TABLE IF EXISTS mimiciv_derived.nontempvar;

DROP TABLE IF EXISTS tmp_mimic_cohort;
DROP TABLE IF EXISTS tmp_hourly_temp;
DROP TABLE IF EXISTS tmp_temp_wide;

-- 1. Cohort and suspected infection
-- SI time is the earlier of a qualifying antibiotic order and paired culture (±6 h).

CREATE TEMP TABLE tmp_mimic_cohort
ON COMMIT DROP
AS

WITH micro AS MATERIALIZED
(
    SELECT
        micro_specimen_id,
        MAX(subject_id) AS subject_id,
        MAX(hadm_id) AS hadm_id,
        MIN(charttime) AS culture_time
    FROM mimiciv_hosp.microbiologyevents
    WHERE charttime IS NOT NULL
      AND subject_id IS NOT NULL
      AND hadm_id IS NOT NULL
    GROUP BY micro_specimen_id
),

abx_rows AS MATERIALIZED
(
    SELECT
        ROW_NUMBER() OVER (
            ORDER BY
                subject_id,
                hadm_id,
                stay_id,
                antibiotic,
                route,
                starttime,
                stoptime
        ) AS abx_row_id,

        subject_id,
        hadm_id,
        stay_id,
        antibiotic AS drug,
        route,
        starttime AS abx_starttime,
        stoptime AS abx_stoptime

    FROM mimiciv_derived.antibiotic

    WHERE subject_id IS NOT NULL
      AND hadm_id IS NOT NULL
      AND stay_id IS NOT NULL
      AND starttime IS NOT NULL
),

abx_candidates AS MATERIALIZED
(
    SELECT
        a.abx_row_id,
        a.subject_id,
        a.hadm_id,
        a.stay_id,
        a.abx_starttime,
        p.pharmacy_id,
        o.ordertime AS abx_ordertime,

        ROW_NUMBER() OVER (
            PARTITION BY a.abx_row_id
            ORDER BY
                CASE WHEN o.ordertime IS NOT NULL THEN 0 ELSE 1 END,
                ABS(EXTRACT(EPOCH FROM (a.abx_starttime-o.ordertime))),
                p.pharmacy_id
        ) AS rn

    FROM abx_rows a

    JOIN mimiciv_hosp.prescriptions p
      ON p.subject_id = a.subject_id
     AND p.hadm_id = a.hadm_id
     AND p.drug = a.drug
     AND p.route = a.route
     AND p.starttime IS NOT DISTINCT FROM a.abx_starttime
     AND p.stoptime IS NOT DISTINCT FROM a.abx_stoptime

    LEFT JOIN mimiciv_hosp.poe o
      ON o.poe_id = p.poe_id
     AND o.poe_seq = p.poe_seq
     AND o.subject_id = p.subject_id
     AND o.hadm_id = p.hadm_id
),

abx_order AS MATERIALIZED
(
    SELECT
        subject_id,
        hadm_id,
        stay_id,
        abx_ordertime
    FROM abx_candidates
    WHERE rn = 1
      AND abx_ordertime IS NOT NULL
),

infection AS MATERIALIZED
(
    SELECT
        a.stay_id,
        MIN(LEAST(m.culture_time,a.abx_ordertime)) AS si_time
    FROM abx_order a
    JOIN micro m
      ON m.subject_id = a.subject_id
     AND m.hadm_id = a.hadm_id
     AND m.culture_time >= a.abx_ordertime - INTERVAL '6 hours'
     AND m.culture_time <= a.abx_ordertime + INTERVAL '6 hours'
    GROUP BY a.stay_id
),

base AS MATERIALIZED
(
    SELECT
        i.subject_id,
        i.hadm_id,
        i.stay_id,

        adm.admittime,
        adm.dischtime,

        i.intime AS icu_intime,
        i.outtime AS icu_outtime,

        adm.deathtime AS admission_deathtime,
        adm.hospital_expire_flag,
        p.dod,

        inf.si_time,

        d.admission_age::integer AS age,

        CASE
            WHEN p.gender='M' THEN 1
            WHEN p.gender='F' THEN 0
            ELSE NULL
        END AS sex,

        CASE
            WHEN d.icustay_seq=1 THEN 1
            WHEN d.icustay_seq IS NULL THEN NULL
            ELSE 0
        END AS first_icu

    FROM mimiciv_icu.icustays i

    LEFT JOIN infection inf
      ON i.stay_id=inf.stay_id

    LEFT JOIN mimiciv_derived.icustay_detail d
      ON i.stay_id=d.stay_id

    LEFT JOIN mimiciv_hosp.admissions adm
      ON i.hadm_id=adm.hadm_id

    LEFT JOIN mimiciv_hosp.patients p
      ON i.subject_id=p.subject_id
),

valid_temp_raw AS MATERIALIZED
(
    SELECT b.stay_id,
           FLOOR(EXTRACT(EPOCH FROM (v.charttime-b.si_time))/3600.0)::integer AS time_hour,
           v.temperature::double precision AS temperature
    FROM base b
    JOIN mimiciv_derived.vitalsign v
      ON v.stay_id=b.stay_id
     AND v.charttime>=b.si_time
     AND v.charttime<b.si_time+INTERVAL '72 hours'
    WHERE b.age>=18 AND b.si_time IS NOT NULL
      AND (b.icu_outtime IS NULL OR b.icu_outtime>b.icu_intime+INTERVAL '24 hours')
      AND (COALESCE(b.admission_deathtime,b.dod::timestamp) IS NULL
           OR COALESCE(b.admission_deathtime,b.dod::timestamp)>b.icu_intime+INTERVAL '24 hours')
      AND v.temperature BETWEEN 32 AND 44
      AND LOWER(TRIM(COALESCE(v.temperature_site,'')))='oral'
      AND (COALESCE(b.admission_deathtime,b.dod::timestamp) IS NULL
           OR FLOOR(EXTRACT(EPOCH FROM (v.charttime-b.si_time))/3600.0)
              < EXTRACT(EPOCH FROM (COALESCE(b.admission_deathtime,b.dod::timestamp)-b.si_time))/3600.0)
),
hourly_temp AS MATERIALIZED
(
    SELECT stay_id,time_hour,AVG(temperature)::double precision AS temperature
    FROM valid_temp_raw WHERE time_hour BETWEEN 0 AND 71
    GROUP BY stay_id,time_hour
),
temp_summary AS MATERIALIZED
(
    SELECT stay_id,
           COUNT(*)::integer AS n_temp_hours,
           COUNT(*) FILTER(WHERE time_hour BETWEEN 0 AND 23)::integer AS temp_day0_nhour,
           COUNT(*) FILTER(WHERE time_hour BETWEEN 24 AND 47)::integer AS temp_day1_nhour,
           COUNT(*) FILTER(WHERE time_hour BETWEEN 48 AND 71)::integer AS temp_day2_nhour,
           COUNT(*) FILTER(WHERE time_hour BETWEEN 24 AND 71)::integer AS temp_later48_nhour,
           MIN(time_hour)::integer AS first_temp_hour
    FROM hourly_temp GROUP BY stay_id
),
cohort AS
(
    SELECT b.*,
           COALESCE(t.n_temp_hours,0)::integer AS n_temp_hours,
           COALESCE(t.temp_day0_nhour,0)::integer AS temp_day0_nhour,
           COALESCE(t.temp_day1_nhour,0)::integer AS temp_day1_nhour,
           COALESCE(t.temp_day2_nhour,0)::integer AS temp_day2_nhour,
           COALESCE(t.temp_later48_nhour,0)::integer AS temp_later48_nhour,
           t.first_temp_hour,
           COALESCE(b.admission_deathtime,b.dod::timestamp) AS death_time
    FROM base b LEFT JOIN temp_summary t ON b.stay_id=t.stay_id
)
SELECT *,
       CASE
         WHEN age IS NULL OR age<18 THEN 1
         WHEN si_time IS NULL THEN 2
         WHEN icu_outtime<=icu_intime+INTERVAL '24 hours'
           OR death_time<=icu_intime+INTERVAL '24 hours' THEN 3
         WHEN temp_day0_nhour<3 OR temp_later48_nhour<3 THEN 4
         WHEN first_icu IS NULL OR first_icu<>1 THEN 5
         ELSE 0
       END::integer AS exclusion_step
FROM cohort
;
CREATE INDEX idx_tmp_cohort_stay
ON tmp_mimic_cohort(stay_id);

CREATE INDEX idx_tmp_cohort_hadm
ON tmp_mimic_cohort(hadm_id);

-- 2. Hourly temperature trajectories
-- Oral temperatures (32–44 °C) are averaged hourly from SI to 72 h.

CREATE TEMP TABLE tmp_hourly_temp
ON COMMIT DROP
AS

SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    c.si_time,

    FLOOR(
        EXTRACT(EPOCH FROM (v.charttime-c.si_time))/3600.0
    )::integer AS time_hour,

    AVG(v.temperature)::double precision AS temperature

FROM tmp_mimic_cohort c

JOIN mimiciv_derived.vitalsign v
  ON v.stay_id=c.stay_id
 AND v.charttime>=c.si_time
 AND v.charttime<c.si_time+INTERVAL '72 hours'
 AND (c.death_time IS NULL OR v.charttime<c.death_time)

WHERE c.exclusion_step=0
  AND v.temperature IS NOT NULL
  AND v.temperature BETWEEN 32 AND 44
  AND v.temperature_site IS NOT NULL
  AND LOWER(TRIM(v.temperature_site))='oral'

GROUP BY
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    c.si_time,
    FLOOR(EXTRACT(EPOCH FROM (v.charttime-c.si_time))/3600.0)::integer

HAVING
    FLOOR(EXTRACT(EPOCH FROM (v.charttime-c.si_time))/3600.0)::integer
    BETWEEN 0 AND 71
;

CREATE INDEX idx_tmp_hourly_temp
ON tmp_hourly_temp(stay_id,time_hour);

-- 3. Wide-format temperature trajectories

DO $$
DECLARE
    time_cols text;
    temp_cols text;
BEGIN

    SELECT STRING_AGG(
        FORMAT(
            'MAX(time_hour) FILTER (WHERE rn=%s) AS time%s',
            i,i
        ),', ' ORDER BY i
    )
    INTO time_cols
    FROM generate_series(1,72) g(i);

    SELECT STRING_AGG(
        FORMAT(
            'MAX(temperature) FILTER (WHERE rn=%s) AS temp%s',
            i,i
        ),', ' ORDER BY i
    )
    INTO temp_cols
    FROM generate_series(1,72) g(i);

    EXECUTE FORMAT(
    $SQL$

        CREATE TEMP TABLE tmp_temp_wide
        ON COMMIT DROP
        AS

        WITH ordered AS
        (
            SELECT
                subject_id,
                hadm_id,
                stay_id,
                si_time,
                time_hour,
                temperature,

                ROW_NUMBER() OVER(
                    PARTITION BY stay_id
                    ORDER BY time_hour
                ) AS rn

            FROM tmp_hourly_temp
        )

        SELECT
            subject_id,
            hadm_id,
            stay_id,
            si_time,
            %s,
            %s

        FROM ordered
        WHERE rn<=72

        GROUP BY
            subject_id,
            hadm_id,
            stay_id,
            si_time

    $SQL$,
    time_cols,
    temp_cols);

END $$;

-- 4. Final cohort table

CREATE TABLE mimiciv_derived.nontempvar AS

SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    c.si_time,

    c.admittime,
    c.dischtime,
    c.icu_intime,
    c.icu_outtime,
    c.death_time,

    c.age,
    c.sex,

    c.temp_day0_nhour,
    c.temp_day1_nhour,
    c.temp_day2_nhour,
    c.temp_later48_nhour,
    c.n_temp_hours,
    c.first_temp_hour

FROM tmp_mimic_cohort c
WHERE c.exclusion_step=0
ORDER BY c.stay_id
;

CREATE UNIQUE INDEX idx_nontempvar_stay
ON mimiciv_derived.nontempvar(stay_id);

CREATE INDEX idx_nontempvar_hadm
ON mimiciv_derived.nontempvar(hadm_id);

CREATE INDEX idx_nontempvar_subject
ON mimiciv_derived.nontempvar(subject_id);

-- 5. Add time1–time72 and temp1–temp72

DO $$
DECLARE
    add_time text;
    add_temp text;
    set_time text;
    set_temp text;
BEGIN

    SELECT STRING_AGG(
        FORMAT('ADD COLUMN time%s integer',i),
        ', ' ORDER BY i
    )
    INTO add_time
    FROM generate_series(1,72) g(i);

    EXECUTE
        'ALTER TABLE mimiciv_derived.nontempvar '||add_time;

    SELECT STRING_AGG(
        FORMAT('ADD COLUMN temp%s double precision',i),
        ', ' ORDER BY i
    )
    INTO add_temp
    FROM generate_series(1,72) g(i);

    EXECUTE
        'ALTER TABLE mimiciv_derived.nontempvar '||add_temp;

    SELECT STRING_AGG(
        FORMAT('time%s=t.time%s',i,i),
        ', ' ORDER BY i
    )
    INTO set_time
    FROM generate_series(1,72) g(i);

    SELECT STRING_AGG(
        FORMAT('temp%s=t.temp%s',i,i),
        ', ' ORDER BY i
    )
    INTO set_temp
    FROM generate_series(1,72) g(i);

    EXECUTE FORMAT(
        'UPDATE mimiciv_derived.nontempvar n
         SET %s,%s
         FROM tmp_temp_wide t
         WHERE n.stay_id=t.stay_id',
         set_time,set_temp
    );

END $$;

-- 6. Cohort flow
CREATE TABLE mimiciv_derived.nontempvar_cohort_flow AS
WITH all_counts AS
(
 SELECT COUNT(*)::bigint AS n FROM tmp_mimic_cohort
), counts AS
(
 SELECT exclusion_step,COUNT(*)::bigint AS n
 FROM tmp_mimic_cohort GROUP BY exclusion_step
)
SELECT x.seq, x.step, x.excluded_n,
       (a.n-SUM(x.excluded_n) OVER(ORDER BY x.seq))::bigint AS remaining_n
FROM (
 SELECT 0 AS seq,'Initial ICU stays'::text AS step,0::bigint AS excluded_n
 UNION ALL SELECT 1,'Age <18 or missing',COALESCE((SELECT n FROM counts WHERE exclusion_step=1),0)
 UNION ALL SELECT 2,'Missing suspected infection (SI)',COALESCE((SELECT n FROM counts WHERE exclusion_step=2),0)
 UNION ALL SELECT 3,'ICU exit or death within 24h of ICU admission',COALESCE((SELECT n FROM counts WHERE exclusion_step=3),0)
 UNION ALL SELECT 4,'Hourly oral temperatures: <3 in 0-24h OR <3 in 24-72h',COALESCE((SELECT n FROM counts WHERE exclusion_step=4),0)
 UNION ALL SELECT 5,'Non-first ICU or missing sequence',COALESCE((SELECT n FROM counts WHERE exclusion_step=5),0)
) x CROSS JOIN all_counts a;

DO $$
DECLARE
    r record;
BEGIN
    RAISE NOTICE '=== MIMIC-IV COHORT FLOW ===';
    FOR r IN
        SELECT *
        FROM mimiciv_derived.nontempvar_cohort_flow
        ORDER BY seq
    LOOP
        RAISE NOTICE '% | excluded: % | remaining: %',
            r.step, r.excluded_n, r.remaining_n;
    END LOOP;
    RAISE NOTICE 'Temperature: oral, 32-44 C, hourly averaged, SI+0-72h; >=3 hours in D0 and >=3 hours in D1+D2.';
END $$;


-- 7. Height, weight, and BMI

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN height double precision,
ADD COLUMN weight double precision,
ADD COLUMN bmi double precision;

WITH anthropometric_raw AS MATERIALIZED
(
    SELECT
        n.stay_id,
        ce.charttime,

        CASE
            WHEN ce.itemid=226730
                THEN ce.valuenum
            WHEN ce.itemid=226707
                THEN ce.valuenum*2.54
        END::double precision AS height_cm,

        CASE
            WHEN ce.itemid IN (226512,224639)
                THEN ce.valuenum
            WHEN ce.itemid=226531
                THEN ce.valuenum*0.45359237
        END::double precision AS weight_kg

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_icu.chartevents ce
      ON ce.stay_id=n.stay_id
     AND ce.charttime>=n.icu_intime-INTERVAL '24 hours'
     AND ce.charttime<n.icu_intime+INTERVAL '24 hours'

    WHERE ce.valuenum IS NOT NULL
      AND ce.itemid IN (
          226730,
          226707,
          226512,
          226531,
          224639
      )
),

height_rank AS
(
    SELECT
        n.stay_id,
        a.height_cm,

        ROW_NUMBER() OVER(
            PARTITION BY n.stay_id
            ORDER BY
                CASE WHEN a.charttime<=n.icu_intime THEN 0 ELSE 1 END,
                ABS(EXTRACT(EPOCH FROM(a.charttime-n.icu_intime))),
                a.charttime
        ) AS rn

    FROM mimiciv_derived.nontempvar n

    JOIN anthropometric_raw a
      ON a.stay_id=n.stay_id

    WHERE a.height_cm BETWEEN 100 AND 250
),

weight_rank AS
(
    SELECT
        n.stay_id,
        a.weight_kg,

        ROW_NUMBER() OVER(
            PARTITION BY n.stay_id
            ORDER BY
                CASE WHEN a.charttime<=n.icu_intime THEN 0 ELSE 1 END,
                ABS(EXTRACT(EPOCH FROM(a.charttime-n.icu_intime))),
                a.charttime
        ) AS rn

    FROM mimiciv_derived.nontempvar n

    JOIN anthropometric_raw a
      ON a.stay_id=n.stay_id

    WHERE a.weight_kg BETWEEN 25 AND 300
),

final AS
(
    SELECT
        n.stay_id,
        h.height_cm,
        w.weight_kg,

        CASE
            WHEN h.height_cm IS NOT NULL
             AND w.weight_kg IS NOT NULL
            THEN
                w.weight_kg/
                POWER(h.height_cm/100.0,2)
        END::double precision AS bmi

    FROM mimiciv_derived.nontempvar n

    LEFT JOIN height_rank h
      ON h.stay_id=n.stay_id
     AND h.rn=1

    LEFT JOIN weight_rank w
      ON w.stay_id=n.stay_id
     AND w.rn=1
)

UPDATE mimiciv_derived.nontempvar n
SET
    height=f.height_cm,
    weight=f.weight_kg,
    bmi=f.bmi
FROM final f
WHERE n.stay_id=f.stay_id;

-- 8. Comorbidities and Charlson index
-- ICD-9/10 mappings; Charlson from the official MIMIC-derived table.

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN htn integer,
ADD COLUMN chf integer,
ADD COLUMN cpd integer,
ADD COLUMN dm integer,
ADD COLUMN ckd integer,
ADD COLUMN liver_dz integer,
ADD COLUMN met_cancer integer,
ADD COLUMN immune_dys integer,
ADD COLUMN charlson integer;

DROP TABLE IF EXISTS tmp_comorbidity_codes;

DROP TABLE IF EXISTS tmp_comorbidity_patient;

CREATE TEMP TABLE tmp_comorbidity_codes

ON COMMIT PRESERVE ROWS

AS

WITH dictionary AS (

    SELECT

        icd_version,

        icd_code,

        long_title,

        UPPER(

            REGEXP_REPLACE(

                BTRIM(icd_code),

                '[^A-Za-z0-9]',

                '',

                'g'

            )

        ) AS code

    FROM mimiciv_hosp.d_icd_diagnoses

),

flags AS (

    SELECT

        d.*,

CASE WHEN

    (

        icd_version = 9

        AND code ~ '^40[1-5]'

    )

    OR

    (

        icd_version = 10

        AND code ~ '^I(10|11|12|13|15)'

    )

THEN 1 ELSE 0 END AS htn,

CASE WHEN

    (

        icd_version = 9

        AND (

            (

                code ~ '^428'

                AND code NOT IN (

                    '42821',

                    '42831',

                    '42841'

                )

            )

            OR code IN (

                '39891',

                '40201','40211','40291',

                '40401','40403',

                '40411','40413',

                '40491','40493'

            )

        )

    )

    OR

    (

        icd_version = 10

        AND (

            (

                code ~ '^I50'

                AND code NOT IN (

                    'I5021',

                    'I5031',

                    'I5041',

                    'I50811'

                )

            )

            OR code IN (

                'I099',

                'I110',

                'I130',

                'I132',

                'I255',

                'P290'

            )

        )

    )

THEN 1 ELSE 0 END AS chf,

CASE WHEN

    (

        icd_version = 9

        AND (

            code ~ '^49[0-6]'

            OR code ~ '^50[0-5]'

            OR code IN (

                '4168',

                '4169',

                '5064',

                '5081',

                '5088'

            )

        )

    )

    OR

    (

        icd_version = 10

        AND (

            code ~ '^J4[0-7]'

            OR code ~ '^J6[0-7]'

            OR code IN (

                'I278',

                'I279',

                'J684',

                'J688',

                'J689',

                'J701',

                'J703',

                'J704'

            )

        )

    )

THEN 1 ELSE 0 END AS cpd,

CASE WHEN

    (

        icd_version = 9

        AND code ~ '^250'

    )

    OR

    (

        icd_version = 10

        AND code ~ '^E(08|09|10|11|13|14)'

    )

THEN 1 ELSE 0 END AS dm,

CASE WHEN

    (

        icd_version = 9

        AND (

            code ~ '^582'

            OR code ~ '^585'

            OR code ~ '^586'

            OR code ~ '^403'

            OR code ~ '^404'

            OR code ~ '^2504'

            OR code IN (

                'V4511',

                'V4512',

                'V560',

                'V568'

            )

        )

    )

    OR

    (

        icd_version = 10

        AND (

            code ~ '^N03'

            OR code ~ '^N11'

            OR code ~ '^N18'

            OR code ~ '^N19'

            OR code ~ '^I12'

            OR code ~ '^I13'

            OR code ~ '^E(08|09|10|11|13)2[12]'

            OR code IN (

                'Z992',

                'Z490',

                'Z491',

                'Z492'

            )

        )

    )

THEN 1 ELSE 0 END AS ckd,

CASE WHEN

    (

        icd_version = 9

        AND (

            (

                code ~ '^571'

                AND code NOT IN (

                    '5711'

                )

            )

            OR code ~ '^070(2|3|4|5)'

            OR code IN (

                '5723'

            )

        )

    )

    OR

    (

        icd_version = 10

        AND (

            code ~ '^B18'

            OR (

                code ~ '^K70'

                AND code !~ '^K701'

            )

            OR (

                code ~ '^K72'

                AND code !~ '^K720'

            )

            OR code ~ '^K73'

            OR code ~ '^K74'

            OR code ~ '^K754'

            OR code ~ '^K7581'

            OR code IN (

                'K760',

                'K761',

                'K765',

                'K766',

                'K767',

                'K7681',

                'K7682',

                'K7689',

                'K769'

            )

        )

    )

THEN 1 ELSE 0 END AS liver_dz,

CASE WHEN

    (

        icd_version = 9

        AND code ~ '^19[678]'

    )

    OR

    (

        icd_version = 10

        AND code ~ '^C7[789]'

    )

THEN 1 ELSE 0 END AS met_cancer,

CASE WHEN

    (

        icd_version = 9

        AND (

            code ~ '^7100'

            OR code ~ '^446'

            OR code ~ '^4476'

            OR code ~ '^3580'

            OR code ~ '^340'

            OR code ~ '^3570'

            OR code ~ '^279[0123]'

            OR code ~ '^28731'

            OR code ~ '^2041'

            OR code ~ '^V42'

            OR code ~ '^9968'

        )

    )

    OR

    (

        icd_version = 10

        AND (

            code ~ '^M32'

            OR code ~ '^M30'

            OR code ~ '^M31'

            OR code ~ '^I776'

            OR code ~ '^G70[012]'

            OR code ~ '^G35'

            OR code ~ '^G610'

            OR code ~ '^D8[0123]'

            OR code IN (

                'D840',

                'D841',

                'D848',

                'D8489',

                'D849'

            )

            OR code ~ '^D693'

            OR code ~ '^C911'

            OR code ~ '^Z94'

            OR code ~ '^T86'

        )

    )

THEN 1 ELSE 0 END AS immune_dys

    FROM dictionary d

)

SELECT *

FROM flags;

CREATE INDEX idx_comorbidity_codes

ON tmp_comorbidity_codes(icd_version, code);

CREATE TEMP TABLE tmp_comorbidity_patient

ON COMMIT PRESERVE ROWS

AS

SELECT

    n.stay_id,

    COALESCE(MAX(c.htn),0)::integer AS htn,

    COALESCE(MAX(c.chf),0)::integer AS chf,

    COALESCE(MAX(c.cpd),0)::integer AS cpd,

    COALESCE(MAX(c.dm),0)::integer AS dm,

    COALESCE(MAX(c.ckd),0)::integer AS ckd,

    COALESCE(MAX(c.liver_dz),0)::integer

        AS liver_dz,

    COALESCE(MAX(c.met_cancer),0)::integer

        AS met_cancer,

    COALESCE(MAX(c.immune_dys),0)::integer

        AS immune_dys

FROM mimiciv_derived.nontempvar n

LEFT JOIN mimiciv_hosp.diagnoses_icd d

    ON d.subject_id = n.subject_id

   AND d.hadm_id = n.hadm_id

LEFT JOIN tmp_comorbidity_codes c

    ON c.icd_version = d.icd_version

   AND c.code = UPPER(

       REGEXP_REPLACE(

           BTRIM(d.icd_code),

           '[^A-Za-z0-9]',

           '',

           'g'

       )

   )

GROUP BY n.stay_id;

CREATE UNIQUE INDEX idx_comorbidity_patient_stay

ON tmp_comorbidity_patient(stay_id);

UPDATE mimiciv_derived.nontempvar n

SET

    htn = c.htn,

    chf = c.chf,

    cpd = c.cpd,

    dm = c.dm,

    ckd = c.ckd,

    liver_dz = c.liver_dz,

    met_cancer = c.met_cancer,

    immune_dys = c.immune_dys

FROM tmp_comorbidity_patient c

WHERE n.stay_id = c.stay_id;

UPDATE mimiciv_derived.nontempvar n

SET charlson = c.charlson_comorbidity_index::integer

FROM mimiciv_derived.charlson c

WHERE n.hadm_id = c.hadm_id;

-- 9. Baseline vital signs
-- Nearest valid measurement within SI ±24 h; ties favor pre-SI.
ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN map_base double precision,
ADD COLUMN hr_base double precision,
ADD COLUMN rr_base double precision,
ADD COLUMN temp_base double precision;

WITH map_rank AS
(
    SELECT DISTINCT ON(n.stay_id)
        n.stay_id,
        v.mbp::double precision AS map_base
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_derived.vitalsign v
      ON v.stay_id=n.stay_id
     AND v.charttime>=n.si_time-INTERVAL '24 hours'
     AND v.charttime<=n.si_time+INTERVAL '24 hours'
    WHERE v.mbp BETWEEN 20 AND 250
    ORDER BY n.stay_id,
        ABS(EXTRACT(EPOCH FROM(v.charttime-n.si_time))),
        CASE WHEN v.charttime<=n.si_time THEN 0 ELSE 1 END,
        v.charttime
)
UPDATE mimiciv_derived.nontempvar n
SET map_base=m.map_base
FROM map_rank m
WHERE n.stay_id=m.stay_id;

WITH hr_rank AS
(
    SELECT DISTINCT ON(n.stay_id)
        n.stay_id,
        v.heart_rate::double precision AS hr_base
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_derived.vitalsign v
      ON v.stay_id=n.stay_id
     AND v.charttime>=n.si_time-INTERVAL '24 hours'
     AND v.charttime<=n.si_time+INTERVAL '24 hours'
    WHERE v.heart_rate>0
      AND v.heart_rate<300
    ORDER BY n.stay_id,
        ABS(EXTRACT(EPOCH FROM(v.charttime-n.si_time))),
        CASE WHEN v.charttime<=n.si_time THEN 0 ELSE 1 END,
        v.charttime
),
rr_rank AS
(
    SELECT DISTINCT ON(n.stay_id)
        n.stay_id,
        v.resp_rate::double precision AS rr_base
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_derived.vitalsign v
      ON v.stay_id=n.stay_id
     AND v.charttime>=n.si_time-INTERVAL '24 hours'
     AND v.charttime<=n.si_time+INTERVAL '24 hours'
    WHERE v.resp_rate>0
      AND v.resp_rate<70
    ORDER BY n.stay_id,
        ABS(EXTRACT(EPOCH FROM(v.charttime-n.si_time))),
        CASE WHEN v.charttime<=n.si_time THEN 0 ELSE 1 END,
        v.charttime
),
temp_rank AS
(
    SELECT DISTINCT ON(n.stay_id)
        n.stay_id,
        v.temperature::double precision AS temp_base
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_derived.vitalsign v
      ON v.stay_id=n.stay_id
     AND v.charttime>=n.si_time-INTERVAL '24 hours'
     AND v.charttime<=n.si_time+INTERVAL '24 hours'
    WHERE v.temperature BETWEEN 32 AND 44
      AND LOWER(TRIM(COALESCE(v.temperature_site,'')))='oral'
    ORDER BY n.stay_id,
        ABS(EXTRACT(EPOCH FROM(v.charttime-n.si_time))),
        CASE WHEN v.charttime<=n.si_time THEN 0 ELSE 1 END,
        v.charttime
)
UPDATE mimiciv_derived.nontempvar n
SET
    hr_base=h.hr_base,
    rr_base=r.rr_base,
    temp_base=t.temp_base
FROM mimiciv_derived.nontempvar x
LEFT JOIN hr_rank h
  ON h.stay_id=x.stay_id
LEFT JOIN rr_rank r
  ON r.stay_id=x.stay_id
LEFT JOIN temp_rank t
  ON t.stay_id=x.stay_id
WHERE n.stay_id=x.stay_id;

-- 10. Baseline laboratory values
-- Nearest valid measurement within SI ±24 h; unmatched values remain NULL.

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN wbc_base double precision,
ADD COLUMN hb_base double precision,
ADD COLUMN plt_base double precision,
ADD COLUMN lactate_base double precision,
ADD COLUMN creatinine_base double precision,
ADD COLUMN glob_base double precision;

-- CBC

WITH raw AS
(
    SELECT
        n.stay_id,
        n.si_time,
        cb.charttime,
        cb.wbc,
        cb.hemoglobin,
        cb.platelet

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.complete_blood_count cb
      ON cb.subject_id=n.subject_id
     AND cb.hadm_id=n.hadm_id
     AND cb.charttime>=n.si_time-INTERVAL '24 hours'
     AND cb.charttime<=n.si_time+INTERVAL '24 hours'
),

wbc AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        wbc::double precision AS value
    FROM raw
    WHERE wbc>0 AND wbc<500
    ORDER BY
        stay_id,
        ABS(EXTRACT(EPOCH FROM(charttime-si_time))),
        CASE WHEN charttime<=si_time THEN 0 ELSE 1 END,
        charttime
),

hb AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        (hemoglobin*10.0)::double precision AS value
    FROM raw
    WHERE hemoglobin>0
      AND hemoglobin*10<300
    ORDER BY
        stay_id,
        ABS(EXTRACT(EPOCH FROM(charttime-si_time))),
        CASE WHEN charttime<=si_time THEN 0 ELSE 1 END,
        charttime
),

plt AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        platelet::double precision AS value
    FROM raw
    WHERE platelet>=0 AND platelet<5000
    ORDER BY
        stay_id,
        ABS(EXTRACT(EPOCH FROM(charttime-si_time))),
        CASE WHEN charttime<=si_time THEN 0 ELSE 1 END,
        charttime
)

UPDATE mimiciv_derived.nontempvar n
SET
    wbc_base=w.value,
    hb_base=h.value,
    plt_base=p.value
FROM mimiciv_derived.nontempvar x
LEFT JOIN wbc w ON w.stay_id=x.stay_id
LEFT JOIN hb h ON h.stay_id=x.stay_id
LEFT JOIN plt p ON p.stay_id=x.stay_id
WHERE n.stay_id=x.stay_id;

-- Creatinine and globulin

WITH raw AS
(
    SELECT
        n.stay_id,
        n.si_time,
        ch.charttime,
        ch.creatinine,
        ch.globulin

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.chemistry ch
      ON ch.subject_id=n.subject_id
     AND ch.hadm_id=n.hadm_id
     AND ch.charttime>=n.si_time-INTERVAL '24 hours'
     AND ch.charttime<=n.si_time+INTERVAL '24 hours'
),

creat AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        creatinine::double precision AS value
    FROM raw
    WHERE creatinine>0
      AND creatinine<50
    ORDER BY
        stay_id,
        ABS(EXTRACT(EPOCH FROM(charttime-si_time))),
        CASE WHEN charttime<=si_time THEN 0 ELSE 1 END,
        charttime
),

glob AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        (globulin*10.0)::double precision AS value
    FROM raw
    WHERE globulin IS NOT NULL
      AND globulin>0
      AND globulin<20
    ORDER BY
        stay_id,
        ABS(EXTRACT(EPOCH FROM(charttime-si_time))),
        CASE WHEN charttime<=si_time THEN 0 ELSE 1 END,
        charttime
)

UPDATE mimiciv_derived.nontempvar n
SET
    creatinine_base=c.value,
    glob_base=g.value
FROM mimiciv_derived.nontempvar x
LEFT JOIN creat c ON c.stay_id=x.stay_id
LEFT JOIN glob g ON g.stay_id=x.stay_id
WHERE n.stay_id=x.stay_id;

-- Lactate

WITH lactate_raw AS
(
    SELECT
        n.stay_id,
        n.si_time,
        bg.charttime,
        bg.lactate::double precision AS lactate

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.bg bg
      ON bg.subject_id=n.subject_id
     AND bg.hadm_id=n.hadm_id
     AND bg.charttime>=n.si_time-INTERVAL '24 hours'
     AND bg.charttime<=n.si_time+INTERVAL '24 hours'

    WHERE bg.lactate>0
      AND bg.lactate<50

    UNION ALL

    SELECT
        n.stay_id,
        n.si_time,
        le.charttime,
        le.valuenum::double precision

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_hosp.labevents le
      ON le.subject_id=n.subject_id
     AND le.hadm_id=n.hadm_id
     AND le.charttime>=n.si_time-INTERVAL '24 hours'
     AND le.charttime<=n.si_time+INTERVAL '24 hours'

    JOIN mimiciv_hosp.d_labitems d
      ON d.itemid=le.itemid

    WHERE LOWER(BTRIM(d.label))='lactate'
      AND le.valuenum>0
      AND le.valuenum<50
),

ranked AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        lactate
    FROM lactate_raw
    ORDER BY
        stay_id,
        ABS(EXTRACT(EPOCH FROM(charttime-si_time))),
        CASE WHEN charttime<=si_time THEN 0 ELSE 1 END,
        charttime
)

UPDATE mimiciv_derived.nontempvar n
SET lactate_base=r.lactate
FROM ranked r
WHERE n.stay_id=r.stay_id;

-- 11. SOFA scores
-- Maximum rolling SOFA overlapping SI +0–24 h and SI +0–72 h.
ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN sofa_baseline integer,
ADD COLUMN sofa_72h integer;

WITH agg AS
(
    SELECT
        n.stay_id,
        MAX(s.sofa_24hours) FILTER (
            WHERE s.starttime<n.si_time+INTERVAL '24 hours'
              AND s.endtime>n.si_time
        )::integer AS sofa_baseline,
        MAX(s.sofa_24hours) FILTER (
            WHERE s.starttime<n.si_time+INTERVAL '72 hours'
              AND s.endtime>n.si_time
        )::integer AS sofa_72h
    FROM mimiciv_derived.nontempvar n
    LEFT JOIN mimiciv_derived.sofa s
      ON s.stay_id=n.stay_id
     AND s.starttime<n.si_time+INTERVAL '72 hours'
     AND s.endtime>n.si_time
     AND s.sofa_24hours IS NOT NULL
    GROUP BY n.stay_id
)
UPDATE mimiciv_derived.nontempvar n
SET sofa_baseline=COALESCE(a.sofa_baseline,0),
    sofa_72h=COALESCE(a.sofa_72h,0)
FROM agg a
WHERE n.stay_id=a.stay_id;

-- 12. Organ support

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN mv_pre integer,
ADD COLUMN vaso_pre integer,
ADD COLUMN crrt_pre integer,

ADD COLUMN mv integer,
ADD COLUMN vaso integer,
ADD COLUMN crrt integer;

WITH mv AS
(
    SELECT
        n.stay_id,

        MAX(CASE
            WHEN v.starttime<n.si_time
             AND COALESCE(v.endtime,n.si_time)>n.admittime
            THEN 1 ELSE 0 END
        )::integer AS mv_pre,

        MAX(CASE
            WHEN v.starttime<n.si_time+INTERVAL '72 hours'
             AND COALESCE(v.endtime,n.si_time+INTERVAL '72 hours')>n.si_time
            THEN 1 ELSE 0 END
        )::integer AS mv

    FROM mimiciv_derived.nontempvar n

LEFT JOIN mimiciv_derived.ventilation v
ON v.stay_id=n.stay_id
AND v.ventilation_status IN (
    'InvasiveVent',
    'NonInvasiveVent'
)
    GROUP BY n.stay_id
),

vaso AS
(
    SELECT
        n.stay_id,

        MAX(CASE
            WHEN va.starttime<n.si_time
             AND COALESCE(va.endtime,n.si_time)>n.admittime
            THEN 1 ELSE 0 END
        )::integer AS vaso_pre,

        MAX(CASE
            WHEN va.starttime<n.si_time+INTERVAL '72 hours'
             AND COALESCE(va.endtime,n.si_time+INTERVAL '72 hours')>n.si_time
            THEN 1 ELSE 0 END
        )::integer AS vaso

    FROM mimiciv_derived.nontempvar n

    LEFT JOIN mimiciv_derived.vasoactive_agent va
      ON va.stay_id=n.stay_id

    GROUP BY n.stay_id
),

crrt AS
(
    SELECT
        n.stay_id,

        MAX(CASE
            WHEN c.charttime>=n.admittime
             AND c.charttime<n.si_time
            THEN 1 ELSE 0 END
        )::integer AS crrt_pre,

        MAX(CASE
            WHEN c.charttime>=n.si_time
             AND c.charttime<n.si_time+INTERVAL '72 hours'
            THEN 1 ELSE 0 END
        )::integer AS crrt

    FROM mimiciv_derived.nontempvar n

    LEFT JOIN mimiciv_derived.crrt c
      ON c.stay_id=n.stay_id
     AND (
            c.system_active=1
         OR (
              c.system_active IS NULL
          AND (
                 c.blood_flow>0
              OR c.dialysate_rate>0
              OR c.replacement_rate>0
              OR c.ultrafiltrate_output>0
          )
         )
     )

    GROUP BY n.stay_id
)

UPDATE mimiciv_derived.nontempvar n
SET
    mv_pre=COALESCE(m.mv_pre,0),
    vaso_pre=COALESCE(v.vaso_pre,0),
    crrt_pre=COALESCE(c.crrt_pre,0),

    mv=COALESCE(m.mv,0),
    vaso=COALESCE(v.vaso,0),
    crrt=COALESCE(c.crrt,0)

FROM mv m
JOIN vaso v USING(stay_id)
JOIN crrt c USING(stay_id)

WHERE n.stay_id=m.stay_id;

-- 13. Longitudinal laboratory values
-- Daily means for D0–D6 using consecutive 24-h intervals.

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN neut_d0 double precision,
ADD COLUMN neut_d1 double precision,
ADD COLUMN neut_d2 double precision,
ADD COLUMN neut_d3 double precision,
ADD COLUMN neut_d4 double precision,
ADD COLUMN neut_d5 double precision,
ADD COLUMN neut_d6 double precision,
ADD COLUMN lymph_d0 double precision,
ADD COLUMN lymph_d1 double precision,
ADD COLUMN lymph_d2 double precision,
ADD COLUMN lymph_d3 double precision,
ADD COLUMN lymph_d4 double precision,
ADD COLUMN lymph_d5 double precision,
ADD COLUMN lymph_d6 double precision,
ADD COLUMN nlr_d0 double precision,
ADD COLUMN nlr_d1 double precision,
ADD COLUMN nlr_d2 double precision,
ADD COLUMN nlr_d3 double precision,
ADD COLUMN nlr_d4 double precision,
ADD COLUMN nlr_d5 double precision,
ADD COLUMN nlr_d6 double precision,
ADD COLUMN plt_d0 double precision,
ADD COLUMN plt_d1 double precision,
ADD COLUMN plt_d2 double precision,
ADD COLUMN plt_d3 double precision,
ADD COLUMN plt_d4 double precision,
ADD COLUMN plt_d5 double precision,
ADD COLUMN plt_d6 double precision,
ADD COLUMN pt_d0 double precision,
ADD COLUMN pt_d1 double precision,
ADD COLUMN pt_d2 double precision,
ADD COLUMN pt_d3 double precision,
ADD COLUMN pt_d4 double precision,
ADD COLUMN pt_d5 double precision,
ADD COLUMN pt_d6 double precision,
ADD COLUMN aptt_d0 double precision,
ADD COLUMN aptt_d1 double precision,
ADD COLUMN aptt_d2 double precision,
ADD COLUMN aptt_d3 double precision,
ADD COLUMN aptt_d4 double precision,
ADD COLUMN aptt_d5 double precision,
ADD COLUMN aptt_d6 double precision,
ADD COLUMN fibrinogen_d0 double precision,
ADD COLUMN fibrinogen_d1 double precision,
ADD COLUMN fibrinogen_d2 double precision,
ADD COLUMN fibrinogen_d3 double precision,
ADD COLUMN fibrinogen_d4 double precision,
ADD COLUMN fibrinogen_d5 double precision,
ADD COLUMN fibrinogen_d6 double precision,
ADD COLUMN inr_d0 double precision,
ADD COLUMN inr_d1 double precision,
ADD COLUMN inr_d2 double precision,
ADD COLUMN inr_d3 double precision,
ADD COLUMN inr_d4 double precision,
ADD COLUMN inr_d5 double precision,
ADD COLUMN inr_d6 double precision;

-- Neutrophils, lymphocytes, and NLR
WITH diff_raw AS MATERIALIZED
(
    SELECT
        n.stay_id,

        FLOOR(
            EXTRACT(EPOCH FROM(b.charttime-n.si_time))/86400.0
        )::integer AS d,

        COALESCE(
            CASE
                WHEN b.neutrophils_abs>=0
                 AND b.neutrophils_abs<500
                THEN b.neutrophils_abs
            END,

            CASE
                WHEN b.wbc>0 AND b.wbc<500
                 AND b.neutrophils BETWEEN 0 AND 100
                THEN b.wbc*b.neutrophils/100.0
            END
        )::double precision AS neut,

        COALESCE(
            CASE
                WHEN b.lymphocytes_abs>=0
                 AND b.lymphocytes_abs<100
                THEN b.lymphocytes_abs
            END,

            CASE
                WHEN b.wbc>0 AND b.wbc<500
                 AND b.lymphocytes BETWEEN 0 AND 100
                THEN b.wbc*b.lymphocytes/100.0
            END
        )::double precision AS lymph

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.blood_differential b
      ON b.subject_id=n.subject_id
     AND b.hadm_id=n.hadm_id
     AND b.charttime>=n.si_time
     AND b.charttime<n.si_time+INTERVAL '7 days'
),

diff AS
(
    SELECT
        *,
        CASE
            WHEN lymph>0
             AND neut>=0
             AND neut/lymph<1000
            THEN neut/lymph
        END AS nlr
    FROM diff_raw
),

diff_daily AS
(
    SELECT
        stay_id,
        AVG(neut) FILTER(WHERE d=0) AS neut_d0,
        AVG(neut) FILTER(WHERE d=1) AS neut_d1,
        AVG(neut) FILTER(WHERE d=2) AS neut_d2,
        AVG(neut) FILTER(WHERE d=3) AS neut_d3,
        AVG(neut) FILTER(WHERE d=4) AS neut_d4,
        AVG(neut) FILTER(WHERE d=5) AS neut_d5,
        AVG(neut) FILTER(WHERE d=6) AS neut_d6,

        AVG(lymph) FILTER(WHERE d=0) AS lymph_d0,
        AVG(lymph) FILTER(WHERE d=1) AS lymph_d1,
        AVG(lymph) FILTER(WHERE d=2) AS lymph_d2,
        AVG(lymph) FILTER(WHERE d=3) AS lymph_d3,
        AVG(lymph) FILTER(WHERE d=4) AS lymph_d4,
        AVG(lymph) FILTER(WHERE d=5) AS lymph_d5,
        AVG(lymph) FILTER(WHERE d=6) AS lymph_d6,

        AVG(nlr) FILTER(WHERE d=0) AS nlr_d0,
        AVG(nlr) FILTER(WHERE d=1) AS nlr_d1,
        AVG(nlr) FILTER(WHERE d=2) AS nlr_d2,
        AVG(nlr) FILTER(WHERE d=3) AS nlr_d3,
        AVG(nlr) FILTER(WHERE d=4) AS nlr_d4,
        AVG(nlr) FILTER(WHERE d=5) AS nlr_d5,
        AVG(nlr) FILTER(WHERE d=6) AS nlr_d6

    FROM diff
    WHERE d BETWEEN 0 AND 6
    GROUP BY stay_id
),

-- Platelets
cbc_raw AS
(
    SELECT
        n.stay_id,
        FLOOR(EXTRACT(EPOCH FROM(c.charttime-n.si_time))/86400.0)::integer AS d,
        c.platelet::double precision AS plt

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.complete_blood_count c
      ON c.subject_id=n.subject_id
     AND c.hadm_id=n.hadm_id
     AND c.charttime>=n.si_time
     AND c.charttime<n.si_time+INTERVAL '7 days'

    WHERE c.platelet>=0
      AND c.platelet<5000
),

cbc_daily AS
(
    SELECT
        stay_id,
        AVG(plt) FILTER(WHERE d=0) AS plt_d0,
        AVG(plt) FILTER(WHERE d=1) AS plt_d1,
        AVG(plt) FILTER(WHERE d=2) AS plt_d2,
        AVG(plt) FILTER(WHERE d=3) AS plt_d3,
        AVG(plt) FILTER(WHERE d=4) AS plt_d4,
        AVG(plt) FILTER(WHERE d=5) AS plt_d5,
        AVG(plt) FILTER(WHERE d=6) AS plt_d6
    FROM cbc_raw
    WHERE d BETWEEN 0 AND 6
    GROUP BY stay_id
),

-- PT and aPTT
coag_raw AS
(
    SELECT
        n.stay_id,
        FLOOR(EXTRACT(EPOCH FROM(c.charttime-n.si_time))/86400.0)::integer AS d,
        CASE WHEN c.pt>0 AND c.pt<500 THEN c.pt::double precision END AS pt,
        CASE WHEN c.ptt>0 AND c.ptt<500 THEN c.ptt::double precision END AS aptt

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.coagulation c
      ON c.subject_id=n.subject_id
     AND (
            c.hadm_id=n.hadm_id
            OR (
                c.hadm_id IS NULL
                AND c.charttime>=n.admittime
                AND (n.dischtime IS NULL OR c.charttime<=n.dischtime)
            )
         )
     AND c.charttime>=n.si_time
     AND c.charttime<n.si_time+INTERVAL '7 days'
),

coag_daily AS
(
    SELECT
        stay_id,
        AVG(pt) FILTER(WHERE d=0) AS pt_d0,
        AVG(pt) FILTER(WHERE d=1) AS pt_d1,
        AVG(pt) FILTER(WHERE d=2) AS pt_d2,
        AVG(pt) FILTER(WHERE d=3) AS pt_d3,
        AVG(pt) FILTER(WHERE d=4) AS pt_d4,
        AVG(pt) FILTER(WHERE d=5) AS pt_d5,
        AVG(pt) FILTER(WHERE d=6) AS pt_d6,

        AVG(aptt) FILTER(WHERE d=0) AS aptt_d0,
        AVG(aptt) FILTER(WHERE d=1) AS aptt_d1,
        AVG(aptt) FILTER(WHERE d=2) AS aptt_d2,
        AVG(aptt) FILTER(WHERE d=3) AS aptt_d3,
        AVG(aptt) FILTER(WHERE d=4) AS aptt_d4,
        AVG(aptt) FILTER(WHERE d=5) AS aptt_d5,
        AVG(aptt) FILTER(WHERE d=6) AS aptt_d6
    FROM coag_raw
    WHERE d BETWEEN 0 AND 6
    GROUP BY stay_id
),

-- Fibrinogen
fibrinogen_derived AS
(
    SELECT
        n.stay_id,
        n.si_time,
        c.charttime,
        c.fibrinogen::double precision AS fibrinogen,
        1::integer AS source_rank

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.coagulation c
      ON c.subject_id=n.subject_id
     AND (
            c.hadm_id=n.hadm_id
            OR (
                c.hadm_id IS NULL
                AND c.charttime>=n.admittime
                AND (n.dischtime IS NULL OR c.charttime<=n.dischtime)
            )
         )
     AND c.charttime>=n.si_time
     AND c.charttime<n.si_time+INTERVAL '7 days'

    WHERE c.fibrinogen IS NOT NULL
      AND c.fibrinogen>0
      AND c.fibrinogen<5000
),

fibrinogen_lab AS
(
    SELECT
        n.stay_id,
        n.si_time,
        le.charttime,
        le.valuenum::double precision AS fibrinogen,
        2::integer AS source_rank

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_hosp.labevents le
      ON le.subject_id=n.subject_id
     AND (
            le.hadm_id=n.hadm_id
            OR (
                le.hadm_id IS NULL
                AND le.charttime>=n.admittime
                AND (n.dischtime IS NULL OR le.charttime<=n.dischtime)
            )
         )
     AND le.charttime>=n.si_time
     AND le.charttime<n.si_time+INTERVAL '7 days'

    JOIN mimiciv_hosp.d_labitems di
      ON di.itemid=le.itemid

    WHERE LOWER(BTRIM(COALESCE(di.fluid,'')))='blood'
      AND LOWER(BTRIM(COALESCE(di.label,''))) LIKE 'fibrinogen%'
      AND le.valuenum IS NOT NULL
      AND le.valuenum>0
      AND le.valuenum<5000
),

fibrinogen_all AS
(
    SELECT * FROM fibrinogen_derived
    UNION ALL
    SELECT * FROM fibrinogen_lab
),

fibrinogen_dedup AS
(
    SELECT DISTINCT ON(stay_id,charttime)
        stay_id,
        si_time,
        charttime,
        fibrinogen
    FROM fibrinogen_all
    ORDER BY stay_id,charttime,source_rank
),

fibrinogen_day AS
(
    SELECT
        stay_id,
        FLOOR(EXTRACT(EPOCH FROM(charttime-si_time))/86400.0)::integer AS d,
        fibrinogen
    FROM fibrinogen_dedup
),

fibrinogen_daily AS
(
    SELECT
        stay_id,
        AVG(fibrinogen) FILTER(WHERE d=0) AS fibrinogen_d0,
        AVG(fibrinogen) FILTER(WHERE d=1) AS fibrinogen_d1,
        AVG(fibrinogen) FILTER(WHERE d=2) AS fibrinogen_d2,
        AVG(fibrinogen) FILTER(WHERE d=3) AS fibrinogen_d3,
        AVG(fibrinogen) FILTER(WHERE d=4) AS fibrinogen_d4,
        AVG(fibrinogen) FILTER(WHERE d=5) AS fibrinogen_d5,
        AVG(fibrinogen) FILTER(WHERE d=6) AS fibrinogen_d6
    FROM fibrinogen_day
    WHERE d BETWEEN 0 AND 6
    GROUP BY stay_id
),

-- INR (PT)
inr_derived AS
(
    SELECT
        n.stay_id,
        n.si_time,
        c.charttime,
        c.inr::double precision AS inr,
        1::integer AS source_rank

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_derived.coagulation c
      ON c.subject_id=n.subject_id
     AND (
            c.hadm_id=n.hadm_id
            OR (
                c.hadm_id IS NULL
                AND c.charttime>=n.admittime
                AND (n.dischtime IS NULL OR c.charttime<=n.dischtime)
            )
         )
     AND c.charttime>=n.si_time
     AND c.charttime<n.si_time+INTERVAL '7 days'

    WHERE c.inr IS NOT NULL
      AND c.inr>0
      AND c.inr<50
),

inr_lab AS
(
    SELECT
        n.stay_id,
        n.si_time,
        le.charttime,
        le.valuenum::double precision AS inr,
        2::integer AS source_rank

    FROM mimiciv_derived.nontempvar n

    JOIN mimiciv_hosp.labevents le
      ON le.subject_id=n.subject_id
     AND (
            le.hadm_id=n.hadm_id
            OR (
                le.hadm_id IS NULL
                AND le.charttime>=n.admittime
                AND (n.dischtime IS NULL OR le.charttime<=n.dischtime)
            )
         )
     AND le.charttime>=n.si_time
     AND le.charttime<n.si_time+INTERVAL '7 days'

    JOIN mimiciv_hosp.d_labitems di
      ON di.itemid=le.itemid

    WHERE LOWER(BTRIM(COALESCE(di.fluid,'')))='blood'
      AND LOWER(REPLACE(BTRIM(COALESCE(di.label,'')),' ',''))='inr(pt)'
      AND le.valuenum IS NOT NULL
      AND le.valuenum>0
      AND le.valuenum<50
),

inr_all AS
(
    SELECT * FROM inr_derived
    UNION ALL
    SELECT * FROM inr_lab
),

inr_dedup AS
(
    SELECT DISTINCT ON(stay_id,charttime)
        stay_id,
        si_time,
        charttime,
        inr
    FROM inr_all
    ORDER BY stay_id,charttime,source_rank
),

inr_day AS
(
    SELECT
        stay_id,
        FLOOR(EXTRACT(EPOCH FROM(charttime-si_time))/86400.0)::integer AS d,
        inr
    FROM inr_dedup
),

inr_daily AS
(
    SELECT
        stay_id,
        AVG(inr) FILTER(WHERE d=0) AS inr_d0,
        AVG(inr) FILTER(WHERE d=1) AS inr_d1,
        AVG(inr) FILTER(WHERE d=2) AS inr_d2,
        AVG(inr) FILTER(WHERE d=3) AS inr_d3,
        AVG(inr) FILTER(WHERE d=4) AS inr_d4,
        AVG(inr) FILTER(WHERE d=5) AS inr_d5,
        AVG(inr) FILTER(WHERE d=6) AS inr_d6
    FROM inr_day
    WHERE d BETWEEN 0 AND 6
    GROUP BY stay_id
)

UPDATE mimiciv_derived.nontempvar n
SET
    neut_d0=d.neut_d0,
    neut_d1=d.neut_d1,
    neut_d2=d.neut_d2,
    neut_d3=d.neut_d3,
    neut_d4=d.neut_d4,
    neut_d5=d.neut_d5,
    neut_d6=d.neut_d6,
    lymph_d0=d.lymph_d0,
    lymph_d1=d.lymph_d1,
    lymph_d2=d.lymph_d2,
    lymph_d3=d.lymph_d3,
    lymph_d4=d.lymph_d4,
    lymph_d5=d.lymph_d5,
    lymph_d6=d.lymph_d6,
    nlr_d0=d.nlr_d0,
    nlr_d1=d.nlr_d1,
    nlr_d2=d.nlr_d2,
    nlr_d3=d.nlr_d3,
    nlr_d4=d.nlr_d4,
    nlr_d5=d.nlr_d5,
    nlr_d6=d.nlr_d6,
    plt_d0=p.plt_d0,
    plt_d1=p.plt_d1,
    plt_d2=p.plt_d2,
    plt_d3=p.plt_d3,
    plt_d4=p.plt_d4,
    plt_d5=p.plt_d5,
    plt_d6=p.plt_d6,
    pt_d0=g.pt_d0,
    pt_d1=g.pt_d1,
    pt_d2=g.pt_d2,
    pt_d3=g.pt_d3,
    pt_d4=g.pt_d4,
    pt_d5=g.pt_d5,
    pt_d6=g.pt_d6,
    aptt_d0=g.aptt_d0,
    aptt_d1=g.aptt_d1,
    aptt_d2=g.aptt_d2,
    aptt_d3=g.aptt_d3,
    aptt_d4=g.aptt_d4,
    aptt_d5=g.aptt_d5,
    aptt_d6=g.aptt_d6,
    fibrinogen_d0=f.fibrinogen_d0,
    fibrinogen_d1=f.fibrinogen_d1,
    fibrinogen_d2=f.fibrinogen_d2,
    fibrinogen_d3=f.fibrinogen_d3,
    fibrinogen_d4=f.fibrinogen_d4,
    fibrinogen_d5=f.fibrinogen_d5,
    fibrinogen_d6=f.fibrinogen_d6,
    inr_d0=r.inr_d0,
    inr_d1=r.inr_d1,
    inr_d2=r.inr_d2,
    inr_d3=r.inr_d3,
    inr_d4=r.inr_d4,
    inr_d5=r.inr_d5,
    inr_d6=r.inr_d6

FROM mimiciv_derived.nontempvar x

LEFT JOIN diff_daily d
  ON d.stay_id=x.stay_id

LEFT JOIN cbc_daily p
  ON p.stay_id=x.stay_id

LEFT JOIN coag_daily g
  ON g.stay_id=x.stay_id

LEFT JOIN fibrinogen_daily f
  ON f.stay_id=x.stay_id

LEFT JOIN inr_daily r
  ON r.stay_id=x.stay_id

WHERE n.stay_id=x.stay_id;

-- 14. Microbiological categories
-- Exact organism-name mapping to GN, GP, fungal, and other categories.

DROP TABLE IF EXISTS tmp_micro_organism_map;
CREATE TEMP TABLE tmp_micro_organism_map
(
    organism_name text PRIMARY KEY,
    pathogen_category text NOT NULL
)
ON COMMIT PRESERVE ROWS;

INSERT INTO tmp_micro_organism_map (organism_name, pathogen_category)
VALUES
    ('cancelled', 'Excluded: cancelled'),
    ('negative', 'Excluded: negative'),
    ('positive for influenza a viral antigen', 'Excluded: virus'),
    ('positive for respiratory syncytial virus (rsv)', 'Excluded: virus'),
    ('positive for parainfluenza type 3', 'Excluded: virus'),
    ('positive for cytomegalovirus', 'Excluded: virus'),
    ('herpes simplex virus type 1', 'Excluded: virus'),
    ('adenovirus', 'Excluded: virus'),
    ('positive for varicella zoster', 'Excluded: virus'),
    ('virus', 'Excluded: virus'),
    ('cytomegalovirus', 'Excluded: virus'),
    ('herpes simplex virus type 2', 'Excluded: virus'),
    ('positive for parainfluenza type 1', 'Excluded: virus'),
    ('respiratory syncytial virus (rsv)', 'Excluded: virus'),
    ('influenza a virus', 'Excluded: virus'),
    ('positive for parainfluenza virus', 'Excluded: virus'),
    ('parainfluenza virus type 3', 'Excluded: virus'),
    ('positive for adenovirus', 'Excluded: virus'),
    ('positive for herpes simplex type 2 (hsv2)', 'Excluded: virus'),
    ('positive for influenza b viral antigen', 'Excluded: virus'),
    ('enterovirus', 'Excluded: virus'),
    ('positive for herpes simplex type 1 (hsv1)', 'Excluded: virus'),
    ('rhinovirus', 'Excluded: virus'),
    ('yeast', 'Fungal'),
    ('candida albicans', 'Fungal'),
    ('candida albicans, presumptive identification', 'Fungal'),
    ('candida glabrata', 'Fungal'),
    ('yeast, presumptively not c. albicans', 'Fungal'),
    ('aspergillus fumigatus complex', 'Fungal'),
    ('aspergillus fumigatus', 'Fungal'),
    ('mold', 'Fungal'),
    ('aspergillus niger', 'Fungal'),
    ('candida parapsilosis', 'Fungal'),
    ('penicillium species', 'Fungal'),
    ('positive for pneumocystis jirovecii (carinii)', 'Fungal'),
    ('candida dubliniensis', 'Fungal'),
    ('candida tropicalis', 'Fungal'),
    ('cryptococcus neoformans', 'Fungal'),
    ('paecilomyces species', 'Fungal'),
    ('aspergillus terreus', 'Fungal'),
    ('candida krusei', 'Fungal'),
    ('cladosporium species', 'Fungal'),
    ('acremonium species', 'Fungal'),
    ('aspergillus sp. not fumigatus, flavus or niger', 'Fungal'),
    ('aspergillus species', 'Fungal'),
    ('dematiaceous mold', 'Fungal'),
    ('exophiala (wangiella) dermatitidis', 'Fungal'),
    ('rhizopus species', 'Fungal'),
    ('trichoderma sp.', 'Fungal'),
    ('aspergillus versicolor group', 'Fungal'),
    ('beauveria bassiana', 'Fungal'),
    ('curvularia sp.', 'Fungal'),
    ('fusarium species', 'Fungal'),
    ('geotrichium species', 'Fungal'),
    ('malassezia pachydermatis', 'Fungal'),
    ('mucor sp.', 'Fungal'),
    ('mycelia sterilia', 'Fungal'),
    ('phoma species', 'Fungal'),
    ('positive for cryptococcal antigen', 'Fungal'),
    ('saccharomyces cerevisiae', 'Fungal'),
    ('stemphylium sp.', 'Fungal'),
    ('trichophyton species', 'Fungal'),
    ('verticillium sp.', 'Fungal'),
    ('escherichia coli', 'GN'),
    ('pseudomonas aeruginosa', 'GN'),
    ('klebsiella pneumoniae', 'GN'),
    ('gram negative rod(s)', 'GN'),
    ('haemophilus influenzae, beta-lactamase negative', 'GN'),
    ('bacteroides fragilis group', 'GN'),
    ('proteus mirabilis', 'GN'),
    ('serratia marcescens', 'GN'),
    ('enterobacter cloacae complex', 'GN'),
    ('gram negative rod #2', 'GN'),
    ('klebsiella oxytoca', 'GN'),
    ('stenotrophomonas maltophilia', 'GN'),
    ('moraxella catarrhalis', 'GN'),
    ('enterobacter aerogenes', 'GN'),
    ('haemophilus influenzae, beta-lactamase positive', 'GN'),
    ('acinetobacter baumannii complex', 'GN'),
    ('citrobacter freundii complex', 'GN'),
    ('enterobacter cloacae', 'GN'),
    ('prevotella species', 'GN'),
    ('gram negative rod #3', 'GN'),
    ('morganella morganii', 'GN'),
    ('gram negative rod #1', 'GN'),
    ('haemophilus species not influenzae', 'GN'),
    ('non-fermenter, not pseudomonas aeruginosa', 'GN'),
    ('citrobacter koseri', 'GN'),
    ('acinetobacter baumannii', 'GN'),
    ('neisseria meningitidis', 'GN'),
    ('presumptive veillonella species', 'GN'),
    ('hafnia alvei', 'GN'),
    ('haemophilus influenzae', 'GN'),
    ('proteus species', 'GN'),
    ('providencia stuartii', 'GN'),
    ('neisseria species', 'GN'),
    ('fusobacterium nucleatum', 'GN'),
    ('presumptive positive for legionella serogroup 1 antigen', 'GN'),
    ('gram negative rod #4', 'GN'),
    ('achromobacter sp.', 'GN'),
    ('burkholderia cepacia group', 'GN'),
    ('salmonella species', 'GN'),
    ('enterobacter asburiae', 'GN'),
    ('legionella pneumophila', 'GN'),
    ('alcaligenes species', 'GN'),
    ('anaerobic gram negative rod(s)', 'GN'),
    ('bacteroides species', 'GN'),
    ('chryseobacterium indologenes', 'GN'),
    ('enterobacteriaceae', 'GN'),
    ('pantoea species', 'GN'),
    ('aeromonas hydrophila', 'GN'),
    ('campylobacter jejuni', 'GN'),
    ('fusobacterium species', 'GN'),
    ('haemophilus sp', 'GN'),
    ('proteus hauseri', 'GN'),
    ('proteus vulgaris', 'GN'),
    ('pseudomonas species', 'GN'),
    ('achromobacter (alcaligenes) dentrificans', 'GN'),
    ('citrobacter species', 'GN'),
    ('elizabethkingia (chryseobacterium) menigoseptica', 'GN'),
    ('enterobacter gergoviae', 'GN'),
    ('klebsiella (raoultella) planticola', 'GN'),
    ('pasteurella multocida', 'GN'),
    ('pasteurella species', 'GN'),
    ('providencia rettgeri', 'GN'),
    ('pseudomonas putida', 'GN'),
    ('raoultella planticola', 'GN'),
    ('achromobacter species', 'GN'),
    ('acinetobacter sp.', 'GN'),
    ('aeromonas species', 'GN'),
    ('cardiobacterium hominis', 'GN'),
    ('citrobacter amalonaticus', 'GN'),
    ('citrobacter sedlakii', 'GN'),
    ('citrobacter youngae', 'GN'),
    ('cronobacter (enterobacter) sakazakii', 'GN'),
    ('cupriavidus pauculus', 'GN'),
    ('desulfovibrio sp.', 'GN'),
    ('enterobacter amnigenus 2', 'GN'),
    ('enterobacter species', 'GN'),
    ('haemophilus parainfluenzae', 'GN'),
    ('klebsiella (raoultella) ornithinolytica', 'GN'),
    ('legionella pneumophila, group 1', 'GN'),
    ('neisseria gonorrhoeae', 'GN'),
    ('porphyromonas species', 'GN'),
    ('proteus vulgaris group', 'GN'),
    ('pseudomonas luteola', 'GN'),
    ('raoultella ornithinolytica', 'GN'),
    ('salmonella telelkebir', 'GN'),
    ('salmonella typhi', 'GN'),
    ('serratia liquefaciens', 'GN'),
    ('serratia odorifera', 'GN'),
    ('serratia rubidaea', 'GN'),
    ('serratia species', 'GN'),
    ('shewanella algae', 'GN'),
    ('staph aureus coag +', 'GP'),
    ('positive for methicillin resistant staph aureus', 'GP'),
    ('staphylococcus, coagulase negative', 'GP'),
    ('enterococcus sp.', 'GP'),
    ('clostridium difficile', 'GP'),
    ('corynebacterium species (diphtheroids)', 'GP'),
    ('streptococcus pneumoniae', 'GP'),
    ('gram positive bacteria', 'GP'),
    ('viridans streptococci', 'GP'),
    ('streptococcus anginosus (milleri) group', 'GP'),
    ('enterococcus faecalis', 'GP'),
    ('enterococcus faecium', 'GP'),
    ('beta streptococcus group b', 'GP'),
    ('probable enterococcus', 'GP'),
    ('staphylococcus epidermidis', 'GP'),
    ('gram positive coccus(cocci)', 'GP'),
    ('lactobacillus species', 'GP'),
    ('propionibacterium acnes', 'GP'),
    ('beta streptococcus group a', 'GP'),
    ('gram positive rods', 'GP'),
    ('clostridium perfringens', 'GP'),
    ('beta streptococci, not group a', 'GP'),
    ('anaerobic gram positive coccus(i)', 'GP'),
    ('staphylococcus species', 'GP'),
    ('bacillus species; not anthracis', 'GP'),
    ('beta streptococcus group g', 'GP'),
    ('clostridium species not c. perfringens or c. septicum', 'GP'),
    ('cutibacterium (propionibacterium) acnes', 'GP'),
    ('presumptive streptococcus bovis', 'GP'),
    ('beta streptococcus group c', 'GP'),
    ('staphylococcus lugdunensis', 'GP'),
    ('propionibacterium species', 'GP'),
    ('staphylococcus hominis', 'GP'),
    ('cutibacterium species', 'GP'),
    ('presumptive peptostreptococcus species', 'GP'),
    ('streptococcus species', 'GP'),
    ('anaerobic gram positive rod(s)', 'GP'),
    ('probable micrococcus species', 'GP'),
    ('staphylococcus, coagulase negative, presumptively not s. saprophyticus', 'GP'),
    ('streptococcus anginosus', 'GP'),
    ('streptococcus mitis/oralis', 'GP'),
    ('enterococcus gallinarum', 'GP'),
    ('micrococcus/stomatococcus species', 'GP'),
    ('s. aureus positive; mrsa negative', 'GP'),
    ('staphylococcus capitis', 'GP'),
    ('staphylococcus haemolyticus', 'GP'),
    ('aerococcus species', 'GP'),
    ('bacillus species', 'GP'),
    ('enterococcus casseliflavus', 'GP'),
    ('listeria monocytogenes', 'GP'),
    ('abiotrophia/granulicatella species', 'GP'),
    ('actinomyces odontolyticus', 'GP'),
    ('aerococcus urinae', 'GP'),
    ('beta streptococcus', 'GP'),
    ('corynebacterium urealyticum sp. nov.', 'GP'),
    ('enterococcus avium', 'GP'),
    ('enterococcus raffinosus', 'GP'),
    ('nocardia asteroides complex', 'GP'),
    ('presumptive clostridium perfringens', 'GP'),
    ('presumptive propionibacterium acnes', 'GP'),
    ('staphylococcus warneri', 'GP'),
    ('streptococcus salivarius ssp. salivarius', 'GP'),
    ('actinomyces israelii', 'GP'),
    ('bifidobacterium longum', 'GP'),
    ('brevibacterium casei', 'GP'),
    ('clostridium clostridiiforme', 'GP'),
    ('clostridium innocuum', 'GP'),
    ('clostridium species', 'GP'),
    ('corynebacterium striatum', 'GP'),
    ('cutibacterium acnes', 'GP'),
    ('eubacterium limosum', 'GP'),
    ('flavonifractor plautii', 'GP'),
    ('gamma(i.e. non-hemolytic) streptococcus', 'GP'),
    ('gemella morbillorum', 'GP'),
    ('gemella species', 'GP'),
    ('kocuria rosea', 'GP'),
    ('lactobacillus gasseri', 'GP'),
    ('lactococcus species', 'GP'),
    ('micrococcus luteus', 'GP'),
    ('nocardia species', 'GP'),
    ('positive for group b beta streptococci', 'GP'),
    ('resembling micrococcus/stomatococcus species', 'GP'),
    ('staphylococcus auricularis', 'GP'),
    ('staphylococcus lentus', 'GP'),
    ('streptococcus bovis', 'GP'),
    ('streptococcus gallolyticus ssp. pasteurianus (streptococcus bovis)', 'GP'),
    ('streptococcus gordonii', 'GP'),
    ('streptococcus infantarius ssp. coli (str. lutetiensis)', 'GP'),
    ('streptococcus mitis', 'GP'),
    ('streptococcus parasanguinis', 'GP'),
    ('streptococcus porcinus/pseudoporcinus', 'GP'),
    ('streptococcus salivarius', 'GP'),
    ('streptococcus salivarus', 'GP'),
    ('mixed bacterial flora', 'Other'),
    ('positive', 'Other'),
    ('presumptive gardnerella vaginalis', 'Other'),
    ('mycobacterium avium complex', 'Other'),
    ('mycobacterium avium', 'Other'),
    ('acidfast bacilli', 'Other'),
    ('mycobacterium tuberculosis complex', 'Other'),
    ('afb grown in culture; additional information to follow', 'Other'),
    ('mycobacterium fortuitum', 'Other'),
    ('positive for m. tuberculosis by mtd', 'Other'),
    ('few blastocystis hominis', 'Other'),
    ('mycobacterium chimaera intracellulare group', 'Other'),
    ('mycobacterium gordonae', 'Other'),
    ('mycobacterium marseillense', 'Other'),
    ('bacteria', 'Other'),
    ('blastocystis hominis', 'Other'),
    ('chlamydia trachomatis', 'Other'),
    ('cryptosporidium parvum oocysts seen', 'Other'),
    ('gardnerella  vaginalis', 'Other'),
    ('mycobacterium abscessus', 'Other'),
    ('mycobacterium asiaticum', 'Other'),
    ('mycobacterium kansasii', 'Other'),
    ('mycobacterium malmoense', 'Other'),
    ('mycobacterium szulgai', 'Other'),
    ('strongyloides', 'Other');

DROP TABLE IF EXISTS tmp_micro_raw;
CREATE TEMP TABLE tmp_micro_raw
ON COMMIT PRESERVE ROWS
AS
SELECT
    n.stay_id,
    LOWER(TRIM(m.org_name)) AS organism_name
FROM mimiciv_derived.nontempvar n
JOIN mimiciv_hosp.microbiologyevents m
  ON m.subject_id = n.subject_id
 AND m.hadm_id = n.hadm_id
 AND COALESCE(m.charttime, m.chartdate) >= n.admittime
 AND COALESCE(m.charttime, m.chartdate) <= n.si_time + INTERVAL '24 hours'
WHERE NULLIF(TRIM(COALESCE(m.org_name, '')), '') IS NOT NULL;

CREATE INDEX idx_tmp_micro_raw_stay ON tmp_micro_raw(stay_id);
CREATE INDEX idx_tmp_micro_raw_organism ON tmp_micro_raw(organism_name);

DO $$
DECLARE
    v_unmapped text;
BEGIN
    SELECT string_agg(q.organism_name, ', ' ORDER BY q.organism_name)
      INTO v_unmapped
    FROM (
        SELECT DISTINCT r.organism_name
        FROM tmp_micro_raw r
        LEFT JOIN tmp_micro_organism_map mp
          ON mp.organism_name = r.organism_name
        WHERE mp.organism_name IS NULL
    ) q;

    IF v_unmapped IS NOT NULL THEN
        RAISE EXCEPTION
          'Unmapped organism_name(s) found. Review and add them to tmp_micro_organism_map: %',
          v_unmapped;
    END IF;
END $$;

DROP TABLE IF EXISTS tmp_micro_patient_flags;
CREATE TEMP TABLE tmp_micro_patient_flags
ON COMMIT PRESERVE ROWS
AS
SELECT
    r.stay_id,
    MAX((mp.pathogen_category = 'GN')::integer) AS gn,
    MAX((mp.pathogen_category = 'GP')::integer) AS gp,
    MAX((mp.pathogen_category = 'Fungal')::integer) AS fungal,
    MAX((mp.pathogen_category = 'Other')::integer) AS other
FROM tmp_micro_raw r
JOIN tmp_micro_organism_map mp
  ON mp.organism_name = r.organism_name
WHERE mp.pathogen_category IN ('GN', 'GP', 'Fungal', 'Other')
GROUP BY r.stay_id;

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN culture_gn integer,
ADD COLUMN culture_gp integer,
ADD COLUMN culture_fungal integer,
ADD COLUMN culture_other integer,
ADD COLUMN culture_negative integer;

UPDATE mimiciv_derived.nontempvar n
SET
    culture_gn = COALESCE(p.gn, 0)::integer,
    culture_gp = COALESCE(p.gp, 0)::integer,
    culture_fungal = COALESCE(p.fungal, 0)::integer,
    culture_other = COALESCE(p.other, 0)::integer,
    culture_negative = CASE
        WHEN COALESCE(p.gn, 0) = 0
         AND COALESCE(p.gp, 0) = 0
         AND COALESCE(p.fungal, 0) = 0
         AND COALESCE(p.other, 0) = 0
        THEN 1 ELSE 0
    END
FROM mimiciv_derived.nontempvar x
LEFT JOIN tmp_micro_patient_flags p
  ON p.stay_id = x.stay_id
WHERE n.stay_id = x.stay_id;

-- 15. Infection sites
-- Diagnosis-based and pathogen-positive specimen evidence are combined.

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN site_abd integer,
ADD COLUMN site_pna integer,
ADD COLUMN site_ssti integer,
ADD COLUMN site_blood integer,
ADD COLUMN site_urine integer,
ADD COLUMN site_cns integer,
ADD COLUMN site_other integer,
ADD COLUMN multi_site integer;

WITH dx AS MATERIALIZED
(
    SELECT
        n.stay_id,
        LOWER(
            COALESCE(di.long_title, '') || ' ' ||
            COALESCE(d.icd_code, '')
        ) AS txt
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_hosp.diagnoses_icd d
      ON d.subject_id = n.subject_id
     AND d.hadm_id = n.hadm_id
    LEFT JOIN mimiciv_hosp.d_icd_diagnoses di
      ON di.icd_code = d.icd_code
     AND di.icd_version = d.icd_version
),

dx_site AS
(
    SELECT
        stay_id,
        MAX((txt ~
            '(appendicitis|cholecystitis|cholangitis|peritonitis|abdominal abscess|diverticulitis|enterocolitis|liver abscess|bowel perforation)'
        )::integer) AS abd,
        MAX((txt ~
            '(pneumonia|bronchopneumonia|aspiration pneumonia|lung abscess|empyema)'
        )::integer) AS pna,
        MAX((txt ~
            '(cellulitis|necrotizing fasciitis|soft tissue infection|wound infection|osteomyelitis|septic arthritis)'
        )::integer) AS ssti,
        MAX((txt ~
            '(bacteremia|septicemia|fungemia|endocarditis)'
        )::integer) AS blood,
        MAX((txt ~
            '(urinary tract infection|pyelonephritis|cystitis|urosepsis|renal abscess)'
        )::integer) AS urine,
        MAX((txt ~
            '(meningitis|encephalitis|ventriculitis|brain abscess|spinal abscess)'
        )::integer) AS cns
    FROM dx
    GROUP BY stay_id
),

micro AS MATERIALIZED
(
    SELECT
        n.stay_id,
        LOWER(COALESCE(m.spec_type_desc, '')) AS specimen
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_hosp.microbiologyevents m
      ON m.subject_id = n.subject_id
     AND m.hadm_id = n.hadm_id
     AND COALESCE(m.charttime, m.chartdate) >= n.admittime
     AND COALESCE(m.charttime, m.chartdate) <= n.si_time + INTERVAL '24 hours'
    JOIN tmp_micro_organism_map mp
      ON mp.organism_name = LOWER(TRIM(m.org_name))
     AND mp.pathogen_category IN ('GN', 'GP', 'Fungal', 'Other')
    WHERE NULLIF(TRIM(COALESCE(m.org_name, '')), '') IS NOT NULL
),

micro_site AS
(
    SELECT
        stay_id,
        MAX((specimen ~
            '(peritoneal|bile|stool|fecal|abdominal|ascitic)'
        )::integer) AS abd,
        MAX((specimen ~
            '(sputum|tracheal|bronchoalveolar|bronchial|pleural)'
        )::integer) AS pna,
        MAX((specimen ~
            '(abscess|wound|skin)'
        )::integer) AS ssti,
        MAX((specimen ~
            '(blood culture|^blood$|catheter tip)'
        )::integer) AS blood,
        MAX((specimen ~ '(urine)')::integer) AS urine,
        MAX((specimen ~
            '(csf|spinal fluid)'
        )::integer) AS cns
    FROM micro
    GROUP BY stay_id
),

final AS
(
    SELECT
        n.stay_id,
        GREATEST(COALESCE(d.abd, 0), COALESCE(m.abd, 0)) AS abd,
        GREATEST(COALESCE(d.pna, 0), COALESCE(m.pna, 0)) AS pna,
        GREATEST(COALESCE(d.ssti, 0), COALESCE(m.ssti, 0)) AS ssti,
        GREATEST(COALESCE(d.blood, 0), COALESCE(m.blood, 0)) AS blood,
        GREATEST(COALESCE(d.urine, 0), COALESCE(m.urine, 0)) AS urine,
        GREATEST(COALESCE(d.cns, 0), COALESCE(m.cns, 0)) AS cns
    FROM mimiciv_derived.nontempvar n
    LEFT JOIN dx_site d
      ON d.stay_id = n.stay_id
    LEFT JOIN micro_site m
      ON m.stay_id = n.stay_id
),

final2 AS
(
    SELECT
        *,
        CASE
            WHEN abd + pna + ssti + blood + urine + cns = 0
            THEN 1 ELSE 0
        END AS other,
        CASE
            WHEN abd + pna + ssti + blood + urine + cns >= 2
            THEN 1 ELSE 0
        END AS multi
    FROM final
)

UPDATE mimiciv_derived.nontempvar n
SET
    site_abd = f.abd,
    site_pna = f.pna,
    site_ssti = f.ssti,
    site_blood = f.blood,
    site_urine = f.urine,
    site_cns = f.cns,
    site_other = f.other,
    multi_site = f.multi
FROM final2 f
WHERE n.stay_id = f.stay_id;

-- 16. IVIG exposure
-- First administration from SI +24 h to SI +7 days.

ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN ivig_flag integer,
ADD COLUMN ivig_time_h double precision;

WITH base AS MATERIALIZED
(
    SELECT
        subject_id,
        hadm_id,
        stay_id,
        si_time
    FROM mimiciv_derived.nontempvar
),

emar AS
(
    SELECT DISTINCT
        b.stay_id,
        e.charttime AS ivig_time,
        1 AS source_rank

    FROM base b

    JOIN mimiciv_hosp.emar e
      ON e.subject_id=b.subject_id
     AND e.hadm_id=b.hadm_id
     AND e.charttime>=b.si_time+INTERVAL '24 hours'
     AND e.charttime<b.si_time+INTERVAL '7 days'

    LEFT JOIN mimiciv_hosp.emar_detail ed
      ON ed.subject_id=e.subject_id
     AND ed.emar_id=e.emar_id
     AND ed.emar_seq=e.emar_seq

    WHERE LOWER(
        COALESCE(e.medication,'') || ' ' ||
        COALESCE(ed.product_description,'')
    ) ~
    '(immune globulin|immune-globulin|immunoglobulin|ivig|gammagard|gamunex|gammaked|bivigam|octagam|flebogamma|privigen)'

    AND LOWER(
        COALESCE(e.medication,'') || ' ' ||
        COALESCE(ed.product_description,'')
    ) !~
    '(rabies|tetanus|rho|rhogam|rhophylac|hepatitis|nabi|hizentra|cuvitru|hyqvia|divigel|anti[ -]?thymocyte|antithymocyte|thymoglobulin)'

    AND LOWER(COALESCE(e.event_txt,'')) IN
        ('administered','delayed administered')
),

input_ivig AS
(
    SELECT DISTINCT
        b.stay_id,
        i.starttime AS ivig_time,
        2 AS source_rank

    FROM base b

    JOIN mimiciv_icu.inputevents i
      ON i.stay_id=b.stay_id
     AND i.starttime>=b.si_time+INTERVAL '24 hours'
     AND i.starttime<b.si_time+INTERVAL '7 days'

    JOIN mimiciv_icu.d_items d
      ON d.itemid=i.itemid

    WHERE LOWER(COALESCE(d.label,'')) ~
    '(immune globulin|immune-globulin|immunoglobulin|ivig|gammagard|gamunex|gammaked|bivigam|octagam|flebogamma|privigen)'

    AND LOWER(COALESCE(d.label,'')) !~
    '(rabies|tetanus|rho|rhogam|rhophylac|hepatitis|nabi|hizentra|cuvitru|hyqvia|divigel|anti[ -]?thymocyte|antithymocyte|thymoglobulin)'
),

rx AS
(
    SELECT DISTINCT
        b.stay_id,
        p.starttime AS ivig_time,
        3 AS source_rank

    FROM base b

    JOIN mimiciv_hosp.prescriptions p
      ON p.subject_id=b.subject_id
     AND p.hadm_id=b.hadm_id
     AND p.starttime>=b.si_time+INTERVAL '24 hours'
     AND p.starttime<b.si_time+INTERVAL '7 days'

    WHERE LOWER(COALESCE(p.drug,'')) ~
    '(immune globulin|immune-globulin|immunoglobulin|ivig|gammagard|gamunex|gammaked|bivigam|octagam|flebogamma|privigen)'

    AND (
        LOWER(COALESCE(p.route,'')) IN ('iv','intravenous')
        OR LOWER(COALESCE(p.route,'')) LIKE 'iv%'
    )

    AND LOWER(COALESCE(p.drug,'')) !~
    '(rabies|tetanus|rho|rhogam|rhophylac|hepatitis|nabi|hizentra|cuvitru|hyqvia|divigel|anti[ -]?thymocyte|antithymocyte|thymoglobulin)'
),

all_ivig AS
(
    SELECT * FROM emar
    UNION ALL
    SELECT * FROM input_ivig
    UNION ALL
    SELECT * FROM rx
),

first_ivig AS
(
    SELECT DISTINCT ON(stay_id)
        stay_id,
        ivig_time

    FROM all_ivig

    ORDER BY
        stay_id,
        ivig_time,
        source_rank
)

UPDATE mimiciv_derived.nontempvar n
SET
    ivig_flag=
        CASE
            WHEN f.ivig_time IS NULL THEN 0
            ELSE 1
        END,

    ivig_time_h=
        CASE
            WHEN f.ivig_time IS NULL THEN NULL
            ELSE
                ROUND(
                    (
                        EXTRACT(
                            EPOCH FROM(f.ivig_time-n.si_time)
                        )/3600.0
                    )::numeric,
                    1
                )::double precision
        END

FROM mimiciv_derived.nontempvar x

LEFT JOIN first_ivig f
  ON f.stay_id=x.stay_id

WHERE n.stay_id=x.stay_id;

-- 17. Mortality outcomes
-- Hospital, ICU, 30-day, and 180-day mortality.
ALTER TABLE mimiciv_derived.nontempvar
ADD COLUMN hosp_death integer,
ADD COLUMN icu_death integer,
ADD COLUMN death_30d integer,
ADD COLUMN death_180d integer;

WITH outcome AS
(
    SELECT
        n.stay_id,
        COALESCE(a.deathtime,p.dod::timestamp) AS any_death_time,
        CASE WHEN a.hospital_expire_flag=1 THEN 1 ELSE 0 END::integer AS hosp_death,
        CASE WHEN a.deathtime IS NOT NULL
                   AND a.deathtime>=n.icu_intime
                   AND (n.icu_outtime IS NULL OR a.deathtime<=n.icu_outtime)
             THEN 1 ELSE 0 END::integer AS icu_death,
        CASE WHEN COALESCE(a.deathtime,p.dod::timestamp)>=n.si_time
                   AND COALESCE(a.deathtime,p.dod::timestamp)<n.si_time+INTERVAL '30 days'
             THEN 1 ELSE 0 END::integer AS death_30d,
        CASE WHEN COALESCE(a.deathtime,p.dod::timestamp)>=n.si_time
                   AND COALESCE(a.deathtime,p.dod::timestamp)<n.si_time+INTERVAL '180 days'
             THEN 1 ELSE 0 END::integer AS death_180d
    FROM mimiciv_derived.nontempvar n
    JOIN mimiciv_hosp.admissions a ON a.hadm_id=n.hadm_id
    LEFT JOIN mimiciv_hosp.patients p ON p.subject_id=n.subject_id
)
UPDATE mimiciv_derived.nontempvar n
SET death_time=o.any_death_time,
    hosp_death=o.hosp_death,
    icu_death=o.icu_death,
    death_30d=o.death_30d,
    death_180d=o.death_180d
FROM outcome o
WHERE n.stay_id=o.stay_id;

-- 18. Finalize extraction

ANALYZE mimiciv_derived.nontempvar;

COMMIT;

-- Final output

SELECT *
FROM mimiciv_derived.nontempvar_cohort_flow
ORDER BY seq;

SELECT *
FROM mimiciv_derived.nontempvar
ORDER BY stay_id;
