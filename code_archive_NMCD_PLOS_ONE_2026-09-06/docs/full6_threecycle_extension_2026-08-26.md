# Three-cycle NHANES full6 extension

## Design

Exploratory extension of the original I/J full6 analysis. The 1999--2000 cycle was added after merging official public BMX and BPX data to the pre-existing CRP cohort. DM was estimated with a per-cycle healthy reference and Ledoit--Wolf covariance. The original operational low-proxy-risk rule and upper-tertile high-DM contrast were retained; the TC/HDL and DM cut points were recalculated within the expanded three-cycle cohort.

## Cohort

Three-cycle full6 cohort: N=7,969; 1,451 all-cause deaths. The low-proxy-risk contrast contains 2,689 participants: high DM 308 (28 deaths) and low DM 2,381 (139 deaths).

## Estimates

- Per-1-SD DM, age/sex-adjusted Cox stratified by cycle: HR 1.112 (95% CI 1.071--1.155); P=3.19e-08.
- Proportional-hazards diagnostic: the continuous per-1-SD estimate had rank-based P=0.00535 and is therefore descriptive only; the primary high-DM contrast had rank-based P=0.174.
- High DM versus low DM within low-proxy-risk participants, age/sex-adjusted Cox stratified by cycle: HR 2.080 (95% CI 1.377--3.141); P=0.000497.
- Age, sex and race/ethnicity adjustment, stratified by cycle: N=2,689; high-DM/low-DM deaths 28/139; HR 2.046 (95% CI 1.345--3.113); P=0.00083.
- Education-adjusted complete-case sensitivity: N=2,105; high-DM/low-DM deaths 10/20; HR 3.396 (95% CI 1.564--7.377); P=0.002. This restricted analysis has fewer exposed events and is not the primary estimate.
- Leave-one-exposed-event-out HR range: 2.000--2.065 across 28 exposed deaths.
- Participant bootstrap (fixed score labels, 200/200 successful draws): median HR 2.014; percentile interval 1.316--2.910.

## Interpretation boundary

The expanded analysis improves event information but remains exploratory, uses an operational low-risk proxy rather than a validated clinical risk score, and lacks design-based survey variance estimation. It must not be presented as clinical reclassification validation.
