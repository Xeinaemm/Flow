-- Fresh registry and task ledger.
PRAGMA foreign_keys=ON;
PRAGMA user_version=1;
PRAGMA synchronous=FULL;
BEGIN IMMEDIATE;
-- BEGIN DDL
-- BEGIN REGISTRY
CREATE TABLE IF NOT EXISTS workflow_identity (
  singleton INTEGER PRIMARY KEY CHECK(singleton=1),
  schema_version INTEGER NOT NULL, profile TEXT NOT NULL CHECK(profile IN ('smoke','production')),
  catalog_sha256 TEXT NOT NULL CHECK(length(catalog_sha256)=64)
);
CREATE TABLE IF NOT EXISTS histories (history TEXT PRIMARY KEY);
CREATE TABLE IF NOT EXISTS scale_factors (factor REAL PRIMARY KEY CHECK(factor>=1 AND factor<=25));
CREATE TABLE IF NOT EXISTS numerical_settings (setting_id INTEGER PRIMARY KEY, background_tolerance REAL NOT NULL, mode_tolerance REAL NOT NULL, UNIQUE(background_tolerance,mode_tolerance));
CREATE TABLE IF NOT EXISTS physical_modes (mode_id INTEGER PRIMARY KEY, wavenumber_mpc REAL NOT NULL UNIQUE CHECK(wavenumber_mpc>0));
CREATE TABLE IF NOT EXISTS sectors (sector TEXT PRIMARY KEY CHECK(sector IN ('scalar','tensor')));
CREATE TABLE IF NOT EXISTS vacuum_windows (window REAL PRIMARY KEY CHECK(window>0 AND window<=1));
CREATE TABLE IF NOT EXISTS quadrature_levels (level INTEGER PRIMARY KEY CHECK(level>0));
CREATE TABLE IF NOT EXISTS background_configurations (
  background_id INTEGER PRIMARY KEY, history TEXT NOT NULL REFERENCES histories, factor REAL NOT NULL REFERENCES scale_factors,
  setting_id INTEGER NOT NULL REFERENCES numerical_settings, UNIQUE(history,factor,setting_id)
);
CREATE TABLE IF NOT EXISTS background_solutions (
  background_id INTEGER PRIMARY KEY REFERENCES background_configurations,
  bounce_field REAL NOT NULL, bounce_velocity REAL NOT NULL, onset_efolds REAL NOT NULL, end_efolds REAL NOT NULL,
  remaining_pivot_efolds REAL NOT NULL, simulation_pivot REAL NOT NULL CHECK(simulation_pivot>0), pivot_hubble REAL NOT NULL,
  reheating_temperature_gev REAL NOT NULL, reheating_efolds REAL NOT NULL, end_density REAL NOT NULL,
  onset_conformal_time REAL NOT NULL, constraint_error REAL NOT NULL, pivot_log_residual REAL NOT NULL
);
CREATE TABLE IF NOT EXISTS perturbation_tasks (
  task_id INTEGER PRIMARY KEY, background_id INTEGER NOT NULL REFERENCES background_configurations,
  mode_id INTEGER NOT NULL REFERENCES physical_modes, sector TEXT NOT NULL REFERENCES sectors,
  UNIQUE(background_id,mode_id,sector)
);
CREATE TABLE IF NOT EXISTS perturbation_results (
  task_id INTEGER NOT NULL REFERENCES perturbation_tasks, window REAL NOT NULL REFERENCES vacuum_windows,
  quadrature_level INTEGER NOT NULL REFERENCES quadrature_levels, vacuum_real REAL NOT NULL, vacuum_frequency REAL NOT NULL CHECK(vacuum_frequency>0),
  objective REAL NOT NULL CHECK(objective>=0), successful_starts INTEGER NOT NULL CHECK(successful_starts>0), quadrature_samples INTEGER NOT NULL,
  early_power REAL NOT NULL CHECK(early_power>0), late_power REAL NOT NULL CHECK(late_power>0), wronskian_error REAL NOT NULL,
  early_evaluation_efolds REAL NOT NULL, late_evaluation_efolds REAL NOT NULL,
  PRIMARY KEY(task_id,window,quadrature_level)
);
CREATE TABLE IF NOT EXISTS gr_configurations (
  gr_configuration_id INTEGER PRIMARY KEY, history TEXT NOT NULL REFERENCES histories,
  setting_id INTEGER NOT NULL REFERENCES numerical_settings, UNIQUE(history,setting_id)
);
CREATE TABLE IF NOT EXISTS gr_tasks (
  gr_task_id INTEGER PRIMARY KEY, gr_configuration_id INTEGER NOT NULL REFERENCES gr_configurations,
  mode_id INTEGER NOT NULL REFERENCES physical_modes, initial_depth REAL NOT NULL CHECK(initial_depth>0), UNIQUE(gr_configuration_id,mode_id,initial_depth)
);
CREATE TABLE IF NOT EXISTS gr_results (
  gr_task_id INTEGER NOT NULL REFERENCES gr_tasks, freeze_efolds REAL NOT NULL, scalar_power REAL NOT NULL CHECK(scalar_power>0), tensor_power REAL NOT NULL CHECK(tensor_power>0), PRIMARY KEY(gr_task_id,freeze_efolds)
);
CREATE VIEW IF NOT EXISTS v_background AS SELECT c.*,n.background_tolerance,n.mode_tolerance,s.* FROM background_configurations c JOIN numerical_settings n USING(setting_id) LEFT JOIN background_solutions s USING(background_id);
CREATE VIEW IF NOT EXISTS v_perturbation_progress AS SELECT t.task_id,t.background_id,t.mode_id,t.sector,COUNT(r.task_id) AS completed_rows FROM perturbation_tasks t LEFT JOIN perturbation_results r USING(task_id) GROUP BY t.task_id;
CREATE VIEW IF NOT EXISTS v_gr_progress AS SELECT t.gr_task_id,t.gr_configuration_id,t.mode_id,t.initial_depth,COUNT(r.gr_task_id) AS completed_rows FROM gr_tasks t LEFT JOIN gr_results r USING(gr_task_id) GROUP BY t.gr_task_id;
CREATE VIEW IF NOT EXISTS v_primordial AS
 SELECT b.history,b.factor,b.setting_id,b.background_tolerance,b.mode_tolerance,m.wavenumber_mpc,t.sector,r.window,r.quadrature_level,r.late_power AS lqc_power,
 CASE t.sector WHEN 'scalar' THEN g.scalar_power ELSE g.tensor_power END AS gr_power,
 r.late_power/CASE t.sector WHEN 'scalar' THEN g.scalar_power ELSE g.tensor_power END AS correction,
 r.late_power/r.early_power-1 AS freeze_change,r.wronskian_error
 FROM perturbation_results r JOIN perturbation_tasks t USING(task_id) JOIN v_background b USING(background_id) JOIN physical_modes m USING(mode_id)
 LEFT JOIN gr_configurations gc ON gc.history=b.history AND gc.setting_id=b.setting_id
 LEFT JOIN gr_tasks gt ON gt.gr_configuration_id=gc.gr_configuration_id AND gt.mode_id=t.mode_id AND gt.initial_depth=(SELECT MAX(initial_depth) FROM gr_tasks)
 LEFT JOIN gr_results g ON g.gr_task_id=gt.gr_task_id AND g.freeze_efolds=11;
CREATE VIEW IF NOT EXISTS v_quadrature_convergence AS SELECT a.task_id,a.window, a.late_power/b.late_power-1 AS relative_change FROM perturbation_results a JOIN perturbation_results b USING(task_id,window) WHERE a.quadrature_level=(SELECT MIN(level) FROM quadrature_levels) AND b.quadrature_level=(SELECT MAX(level) FROM quadrature_levels);
CREATE VIEW IF NOT EXISTS v_tolerance_convergence AS
 SELECT a.history,a.factor,a.wavenumber_mpc,a.sector,a.window,a.quadrature_level,a.lqc_power/b.lqc_power-1 AS relative_change
 FROM v_primordial a JOIN v_primordial b USING(history,factor,wavenumber_mpc,sector,window,quadrature_level)
 WHERE a.setting_id=(SELECT MIN(setting_id) FROM numerical_settings) AND b.setting_id=(SELECT MAX(setting_id) FROM numerical_settings) AND a.setting_id<>b.setting_id;
CREATE VIEW IF NOT EXISTS v_gr_depth_convergence AS
 SELECT a.gr_configuration_id,a.mode_id,a.initial_depth AS lower_depth,b.initial_depth AS higher_depth,x.scalar_power/y.scalar_power-1 AS scalar_change,x.tensor_power/y.tensor_power-1 AS tensor_change
 FROM gr_tasks a JOIN gr_tasks b USING(gr_configuration_id,mode_id) JOIN gr_results x ON x.gr_task_id=a.gr_task_id JOIN gr_results y ON y.gr_task_id=b.gr_task_id
 WHERE a.initial_depth=200 AND b.initial_depth=400 AND x.freeze_efolds=11 AND y.freeze_efolds=11;

-- For a fixed thermal history the pivot remaining e-folds are independent of f,
-- apart from tiny numerical errors. Use the smallest factor as a canonical anchor.
CREATE VIEW IF NOT EXISTS v_gr_configuration AS
 SELECT gc.*,b.remaining_pivot_efolds,b.background_tolerance,b.mode_tolerance
 FROM gr_configurations gc JOIN v_background b USING(history,setting_id)
 WHERE b.factor=(SELECT MIN(factor) FROM scale_factors);
CREATE VIEW IF NOT EXISTS v_pivot_history_spread AS
 SELECT history,setting_id,MAX(remaining_pivot_efolds)-MIN(remaining_pivot_efolds) AS pivot_spread
 FROM background_solutions JOIN background_configurations USING(background_id) GROUP BY history,setting_id;

-- END REGISTRY
-- BEGIN CHECKPOINT
CREATE TABLE checkpoint_schema (
    singleton INTEGER PRIMARY KEY CHECK(singleton=1),
    version INTEGER NOT NULL CHECK(version=3)
);
INSERT INTO checkpoint_schema VALUES(1,3);
CREATE TABLE checkpoint_builds (
    build_id INTEGER PRIMARY KEY,
    catalog_sha256 TEXT NOT NULL,
    source_sha256 TEXT NOT NULL,
    library_sha256 TEXT NOT NULL,
    worker_sha256 TEXT NOT NULL,
    provenance_abi INTEGER NOT NULL,
    science_abi INTEGER NOT NULL,
    background_abi INTEGER NOT NULL,
    perturbation_abi INTEGER NOT NULL,
    classical_abi INTEGER NOT NULL,
    execution_abi INTEGER NOT NULL,
    scheduling_abi INTEGER NOT NULL,
    dispatch_abi INTEGER NOT NULL,
    worker_abi INTEGER NOT NULL,
    ipc_abi INTEGER NOT NULL,
    simd_width INTEGER NOT NULL,
    system TEXT NOT NULL,
    machine TEXT NOT NULL,
    cpu TEXT NOT NULL,
    UNIQUE(catalog_sha256,source_sha256,library_sha256,worker_sha256,provenance_abi,science_abi,background_abi,perturbation_abi,classical_abi,execution_abi,scheduling_abi,dispatch_abi,worker_abi,ipc_abi,simd_width,system,machine,cpu)
);
CREATE TABLE checkpoint_runs (
    run_id INTEGER PRIMARY KEY,
    name TEXT NOT NULL UNIQUE,
    build_id INTEGER NOT NULL REFERENCES checkpoint_builds,
    registry_profile TEXT NOT NULL CHECK(registry_profile IN ('smoke','production')),
    resolution TEXT NOT NULL CHECK(resolution IN ('smoke','production')),
    design_sha256 TEXT NOT NULL CHECK(length(design_sha256)=64),
    created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
);
CREATE TABLE checkpoint_sessions (
    session_id INTEGER PRIMARY KEY,
    run_id INTEGER NOT NULL REFERENCES checkpoint_runs,
    state TEXT NOT NULL CHECK(state IN ('running','finished','failed','interrupted')),
    workers INTEGER NOT NULL CHECK(workers>0),
    task_watchdog_seconds INTEGER NOT NULL,
    priority TEXT NOT NULL,
    enforcement TEXT NOT NULL,
    started_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
    ended_utc TEXT,
    UNIQUE(run_id,session_id)
);
CREATE TABLE checkpoint_tasks (
    run_id INTEGER NOT NULL REFERENCES checkpoint_runs,
    kind INTEGER NOT NULL CHECK(kind IN (1,2,3)),
    task_id INTEGER NOT NULL CHECK(task_id>0),
    input_sha256 TEXT NOT NULL CHECK(length(input_sha256)=64),
    grid_scale INTEGER NOT NULL CHECK(grid_scale=1 OR (kind=2 AND grid_scale IN (2,4))),
    completed_session_id INTEGER,
    result_sha256 TEXT CHECK(result_sha256 IS NULL OR length(result_sha256)=64),
    completed_utc TEXT,
    elapsed REAL,
    cpu_seconds REAL,
    worker_pid INTEGER,
    cache_state INTEGER CHECK(cache_state BETWEEN 0 AND 3),
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,completed_session_id)
        REFERENCES checkpoint_sessions(run_id,session_id),
    CHECK((result_sha256 IS NULL AND completed_session_id IS NULL AND
        completed_utc IS NULL AND elapsed IS NULL AND cpu_seconds IS NULL AND
        worker_pid IS NULL AND cache_state IS NULL) OR
        (result_sha256 IS NOT NULL AND completed_session_id IS NOT NULL AND
        completed_utc IS NOT NULL AND elapsed IS NOT NULL AND elapsed>=0 AND
        cpu_seconds IS NOT NULL AND cpu_seconds>=0 AND worker_pid IS NOT NULL AND
        worker_pid>0 AND cache_state IS NOT NULL))
);
CREATE TABLE checkpoint_background_inputs (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=1),
    task_id INTEGER NOT NULL,
    history INTEGER NOT NULL,
    factor REAL NOT NULL,
    tolerance REAL NOT NULL,
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_mode_inputs (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=2),
    task_id INTEGER NOT NULL,
    field REAL NOT NULL,
    background_tolerance REAL NOT NULL,
    mode_tolerance REAL NOT NULL,
    wavenumber REAL NOT NULL,
    sector INTEGER NOT NULL,
    profile INTEGER NOT NULL,
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_gr_inputs (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=3),
    task_id INTEGER NOT NULL,
    pivot_remaining REAL NOT NULL,
    pivot_ratio REAL NOT NULL,
    depth REAL NOT NULL,
    background_tolerance REAL NOT NULL,
    mode_tolerance REAL NOT NULL,
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_background_rows (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=1),
    task_id INTEGER NOT NULL,
    bounce_field REAL NOT NULL,
    bounce_velocity REAL NOT NULL,
    onset_efolds REAL NOT NULL,
    end_efolds REAL NOT NULL,
    pivot_remaining REAL NOT NULL,
    simulation_pivot REAL NOT NULL,
    pivot_hubble REAL NOT NULL,
    temperature REAL NOT NULL,
    reheating_efolds REAL NOT NULL,
    end_density REAL NOT NULL,
    onset_conformal REAL NOT NULL,
    constraint_error REAL NOT NULL,
    pivot_residual REAL NOT NULL,
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_mode_rows (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=2),
    task_id INTEGER NOT NULL,
    window REAL NOT NULL,
    level INTEGER NOT NULL,
    vacuum_real REAL NOT NULL,
    vacuum_frequency REAL NOT NULL,
    objective REAL NOT NULL,
    successes INTEGER NOT NULL,
    nodes INTEGER NOT NULL,
    power REAL NOT NULL,
    freeze_power REAL NOT NULL,
    wronskian REAL NOT NULL,
    initial_efolds REAL NOT NULL,
    final_efolds REAL NOT NULL,
    PRIMARY KEY(run_id,kind,task_id,window,level),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_gr_rows (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=3),
    task_id INTEGER NOT NULL,
    freeze_efolds REAL NOT NULL,
    scalar_power REAL NOT NULL,
    tensor_power REAL NOT NULL,
    PRIMARY KEY(run_id,kind,task_id,freeze_efolds),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_mode_diagnostics (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=2),
    task_id INTEGER NOT NULL,
    background_constraint REAL NOT NULL,
    onset_efolds REAL NOT NULL,
    end_efolds REAL NOT NULL,
    total_conformal REAL NOT NULL,
    evaluations INTEGER NOT NULL,
    objective_nodes INTEGER NOT NULL,
    objective_grid_passes INTEGER NOT NULL,
    objective_input_node_groups INTEGER NOT NULL,
    sampled_nodes INTEGER NOT NULL,
    max_grid_nodes INTEGER NOT NULL,
    rhs_evaluations INTEGER NOT NULL,
    accepted INTEGER NOT NULL,
    rejected INTEGER NOT NULL,
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);
CREATE TABLE checkpoint_gr_diagnostics (
    run_id INTEGER NOT NULL,
    kind INTEGER NOT NULL CHECK(kind=3),
    task_id INTEGER NOT NULL,
    end_efolds REAL NOT NULL,
    pivot_efolds REAL NOT NULL,
    initial_efolds REAL NOT NULL,
    crossing_efolds REAL NOT NULL,
    pivot_hubble REAL NOT NULL,
    wavenumber REAL NOT NULL,
    initial_ratio REAL NOT NULL,
    crossing_ratio REAL NOT NULL,
    accepted INTEGER NOT NULL,
    rejected INTEGER NOT NULL,
    rhs_evaluations INTEGER NOT NULL,
    PRIMARY KEY(run_id,kind,task_id),
    FOREIGN KEY(run_id,kind,task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id)
);

CREATE TABLE calibration_lineage (run_id INTEGER PRIMARY KEY REFERENCES checkpoint_runs(run_id),source_run_id INTEGER NOT NULL REFERENCES checkpoint_runs(run_id),source_manifest_sha256 TEXT NOT NULL CHECK(length(source_manifest_sha256)=64),bindings_sha256 TEXT NOT NULL CHECK(length(bindings_sha256)=64),CHECK(run_id<>source_run_id));
CREATE TABLE refinement_schema(singleton INTEGER PRIMARY KEY CHECK(singleton=1),version INTEGER NOT NULL CHECK(version=1));
 INSERT INTO refinement_schema VALUES(1,1);
CREATE TABLE refinement_lineage(run_id INTEGER PRIMARY KEY REFERENCES checkpoint_runs(run_id),source_run_id INTEGER NOT NULL,source_kind INTEGER NOT NULL CHECK(source_kind IN (2,3)),source_task_id INTEGER NOT NULL,source_result_sha256 TEXT NOT NULL CHECK(length(source_result_sha256)=64),source_manifest_sha256 TEXT NOT NULL CHECK(length(source_manifest_sha256)=64),FOREIGN KEY(source_run_id,source_kind,source_task_id) REFERENCES checkpoint_tasks(run_id,kind,task_id),CHECK(run_id<>source_run_id));

-- Views of the independently calculated GR reference; no duplicated spectra.
CREATE VIEW IF NOT EXISTS v_gr_modes AS
SELECT c.history, c.setting_id, n.background_tolerance, n.mode_tolerance,
       m.wavenumber_mpc, t.initial_depth, r.freeze_efolds,
       r.scalar_power, r.tensor_power
FROM gr_results r JOIN gr_tasks t USING(gr_task_id)
JOIN gr_configurations c USING(gr_configuration_id)
JOIN numerical_settings n USING(setting_id)
JOIN physical_modes m USING(mode_id);

CREATE VIEW IF NOT EXISTS v_gr_nominal AS
SELECT history, wavenumber_mpc, scalar_power, tensor_power
FROM v_gr_modes
WHERE setting_id=(SELECT MAX(setting_id) FROM numerical_settings)
  AND initial_depth=400 AND freeze_efolds=11;

CREATE VIEW IF NOT EXISTS v_gr_freeze_convergence AS
SELECT a.history, a.setting_id, a.wavenumber_mpc, a.initial_depth,
       a.freeze_efolds, a.scalar_power/b.scalar_power-1 AS scalar_change,
       a.tensor_power/b.tensor_power-1 AS tensor_change
FROM v_gr_modes a JOIN v_gr_modes b
USING(history, setting_id, wavenumber_mpc, initial_depth)
WHERE a.freeze_efolds IN (7,9) AND b.freeze_efolds=11;

CREATE VIEW IF NOT EXISTS v_gr_tolerance_convergence AS
SELECT a.history, a.wavenumber_mpc, a.initial_depth,
       a.scalar_power/b.scalar_power-1 AS scalar_change,
       a.tensor_power/b.tensor_power-1 AS tensor_change
FROM v_gr_modes a JOIN v_gr_modes b
USING(history, wavenumber_mpc, initial_depth, freeze_efolds)
WHERE a.setting_id=(SELECT MIN(setting_id) FROM numerical_settings)
  AND b.setting_id=(SELECT MAX(setting_id) FROM numerical_settings)
  AND a.setting_id<>b.setting_id AND a.freeze_efolds=11;

CREATE VIEW v_registered_tasks AS
SELECT 1 AS kind,background_id AS task_id,setting_id,history,factor,
       NULL AS k_mpc,NULL AS sector,NULL AS depth,background_tolerance,mode_tolerance
FROM background_configurations JOIN numerical_settings USING(setting_id)
UNION ALL
SELECT 2,task_id,setting_id,history,factor,wavenumber_mpc,sector,NULL,
       background_tolerance,mode_tolerance
FROM perturbation_tasks JOIN background_configurations USING(background_id)
JOIN numerical_settings USING(setting_id) JOIN physical_modes USING(mode_id)
UNION ALL
SELECT 3,gr_task_id,setting_id,history,NULL,wavenumber_mpc,NULL,initial_depth,
       background_tolerance,mode_tolerance
FROM gr_tasks JOIN gr_configurations USING(gr_configuration_id)
JOIN numerical_settings USING(setting_id) JOIN physical_modes USING(mode_id);
-- END CHECKPOINT
-- BEGIN TRANSFER
-- Parent-owned transfer-provider interface.
CREATE TABLE transfer_sets (
    transfer_id INTEGER PRIMARY KEY CHECK(transfer_id>0),
    abi INTEGER NOT NULL CHECK(abi=1),
    origin TEXT NOT NULL CHECK(origin IN ('external','fixture')),
    producer TEXT NOT NULL CHECK(length(producer) BETWEEN 1 AND 128),
    source_sha256 TEXT NOT NULL CHECK(length(source_sha256)=64),
    convention TEXT NOT NULL CHECK(convention='fractional-total-tensor-v1'),
    hubble REAL NOT NULL, baryon_density REAL NOT NULL, dark_matter_density REAL NOT NULL,
    optical_depth REAL NOT NULL, neutrino_mass REAL NOT NULL, neutrino_number REAL NOT NULL,
    curvature REAL NOT NULL CHECK(curvature=0), scalar_amplitude REAL NOT NULL,
    temperature REAL NOT NULL,
    ell_max INTEGER NOT NULL CHECK(ell_max BETWEEN 2 AND 2600),
    node_count INTEGER NOT NULL CHECK(node_count BETWEEN 3 AND 20000 AND node_count%2=1)
);
CREATE TABLE transfer_k (
    transfer_id INTEGER NOT NULL REFERENCES transfer_sets(transfer_id),
    node INTEGER NOT NULL CHECK(node>=0),
    k_mpc REAL NOT NULL CHECK(k_mpc>0),
    PRIMARY KEY(transfer_id,node), UNIQUE(transfer_id,k_mpc)
) WITHOUT ROWID;
CREATE TABLE transfer_nodes (
    transfer_id INTEGER NOT NULL, ell INTEGER NOT NULL CHECK(ell BETWEEN 2 AND 2600),
    node INTEGER NOT NULL,
    scalar_t REAL NOT NULL, scalar_e REAL NOT NULL,
    tensor_t REAL NOT NULL, tensor_e REAL NOT NULL, tensor_b REAL NOT NULL,
    PRIMARY KEY(transfer_id,ell,node),
    FOREIGN KEY(transfer_id,node) REFERENCES transfer_k(transfer_id,node)
) WITHOUT ROWID;

-- Derived-spectrum tables.
-- Immutable names; parent-side API owns all inserts and validation.
-- END TRANSFER
-- BEGIN DERIVED
CREATE TABLE IF NOT EXISTS derived_primordial (
    abi INTEGER NOT NULL CHECK(abi=1),
    name TEXT NOT NULL PRIMARY KEY CHECK(length(name) BETWEEN 1 AND 128),
    source_run TEXT NOT NULL,
    run_id INTEGER NOT NULL REFERENCES checkpoint_runs(run_id),
    build_id INTEGER NOT NULL,
    design_sha256 TEXT NOT NULL CHECK(length(design_sha256)=64),
    writer_sha256 TEXT NOT NULL CHECK(length(writer_sha256)=64),
    worker_sha256 TEXT NOT NULL CHECK(length(worker_sha256)=64),
    writer_source_sha256 TEXT NOT NULL CHECK(length(writer_source_sha256)=64),
    writer_system TEXT NOT NULL,
    catalog_sha256 TEXT NOT NULL CHECK(length(catalog_sha256)=64),
    reader_sha256 TEXT NOT NULL CHECK(length(reader_sha256)=64),
    reader_source_sha256 TEXT NOT NULL CHECK(length(reader_source_sha256)=64),
    spectrum_abi INTEGER NOT NULL,
    history INTEGER NOT NULL,
    factor REAL NOT NULL,
    window REAL NOT NULL,
    lower_factor REAL NOT NULL,
    upper_factor REAL NOT NULL,
    normalization REAL NOT NULL,
    tilt REAL NOT NULL,
    raw_scalar_pivot REAL NOT NULL,
    raw_tensor_pivot REAL NOT NULL,
    quadrature_change REAL NOT NULL,
    tolerance_change REAL NOT NULL,
    depth_change REAL NOT NULL,
    gr_modes INTEGER NOT NULL,
    lqc_modes INTEGER NOT NULL,
    node_count INTEGER NOT NULL,
    dependency_count INTEGER NOT NULL,
    dependency_sha256 TEXT NOT NULL CHECK(length(dependency_sha256)=64),
    data_sha256 TEXT NOT NULL CHECK(length(data_sha256)=64),
    record_sha256 TEXT NOT NULL CHECK(length(record_sha256)=64),
    created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS derived_primordial_rows (
    name TEXT NOT NULL REFERENCES derived_primordial(name),
    node INTEGER NOT NULL CHECK(node>=0 AND node<20000),
    k_mpc REAL NOT NULL,
    scalar REAL NOT NULL,
    tensor REAL NOT NULL,
    gr_scalar REAL NOT NULL,
    gr_tensor REAL NOT NULL,
    PRIMARY KEY(name,node)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS derived_angular (
    abi INTEGER NOT NULL CHECK(abi=1),
    name TEXT NOT NULL PRIMARY KEY CHECK(length(name) BETWEEN 1 AND 128),
    primordial_name TEXT NOT NULL REFERENCES derived_primordial(name),
    primordial_record_sha256 TEXT NOT NULL CHECK(length(primordial_record_sha256)=64),
    primordial_data_sha256 TEXT NOT NULL CHECK(length(primordial_data_sha256)=64),
    transfer_id INTEGER NOT NULL,
    bank_sha256 TEXT NOT NULL CHECK(length(bank_sha256)=64),
    origin TEXT NOT NULL,
    producer TEXT NOT NULL,
    provider_source_sha256 TEXT NOT NULL CHECK(length(provider_source_sha256)=64),
    reader_sha256 TEXT NOT NULL CHECK(length(reader_sha256)=64),
    reader_source_sha256 TEXT NOT NULL CHECK(length(reader_source_sha256)=64),
    angular_abi INTEGER NOT NULL,
    bank_abi INTEGER NOT NULL,
    convention TEXT NOT NULL,
    ell_max INTEGER NOT NULL,
    node_count INTEGER NOT NULL,
    k_min REAL NOT NULL,
    k_max REAL NOT NULL,
    hubble REAL NOT NULL,
    baryon_density REAL NOT NULL,
    dark_matter_density REAL NOT NULL,
    optical_depth REAL NOT NULL,
    neutrino_mass REAL NOT NULL,
    neutrino_number REAL NOT NULL,
    curvature REAL NOT NULL,
    scalar_amplitude REAL NOT NULL,
    temperature REAL NOT NULL,
    max_grid_change REAL NOT NULL,
    data_sha256 TEXT NOT NULL CHECK(length(data_sha256)=64),
    record_sha256 TEXT NOT NULL CHECK(length(record_sha256)=64),
    created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS derived_angular_rows (
    name TEXT NOT NULL REFERENCES derived_angular(name),
    ell INTEGER NOT NULL CHECK(ell BETWEEN 2 AND 2600),
    lqc_cl_tt REAL NOT NULL,
    lqc_cl_ee REAL NOT NULL,
    lqc_cl_bb REAL NOT NULL,
    lqc_cl_te REAL NOT NULL,
    gr_cl_tt REAL NOT NULL,
    gr_cl_ee REAL NOT NULL,
    gr_cl_bb REAL NOT NULL,
    gr_cl_te REAL NOT NULL,
    lqc_dl_tt REAL NOT NULL,
    lqc_dl_ee REAL NOT NULL,
    lqc_dl_bb REAL NOT NULL,
    lqc_dl_te REAL NOT NULL,
    gr_dl_tt REAL NOT NULL,
    gr_dl_ee REAL NOT NULL,
    gr_dl_bb REAL NOT NULL,
    gr_dl_te REAL NOT NULL,
    lqc_grid_change REAL NOT NULL,
    gr_grid_change REAL NOT NULL,
    model_change REAL NOT NULL,
    PRIMARY KEY(name,ell)
) WITHOUT ROWID;

CREATE TABLE IF NOT EXISTS derived_refinements(name TEXT NOT NULL REFERENCES derived_primordial(name),child_run_id INTEGER NOT NULL REFERENCES checkpoint_runs(run_id),manifest_sha256 TEXT NOT NULL CHECK(length(manifest_sha256)=64),PRIMARY KEY(name,child_run_id)) WITHOUT ROWID;
-- END DERIVED
-- END DDL

-- BEGIN CMB
-- Additive tables for the CAMB and Planck PR3 prediction pipeline.
CREATE TABLE IF NOT EXISTS cmb_predictions (
    prediction_sha256 TEXT PRIMARY KEY CHECK(length(prediction_sha256)=64),
    source_run TEXT NOT NULL CHECK(length(source_run) BETWEEN 1 AND 80),
    primordial_name TEXT NOT NULL REFERENCES derived_primordial(name),
    configuration_json TEXT NOT NULL,
    likelihood_json TEXT NOT NULL,
    result_sha256 TEXT NOT NULL CHECK(length(result_sha256)=64),
    created_utc TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
) WITHOUT ROWID;

-- Raw C_ell. CMB spectra are in microkelvin squared, phi-phi is dimensionless.
CREATE TABLE IF NOT EXISTS cmb_spectra (
    prediction_sha256 TEXT NOT NULL REFERENCES cmb_predictions(prediction_sha256),
    solution TEXT NOT NULL CHECK(solution IN ('lqc', 'gr')),
    ell INTEGER NOT NULL CHECK(ell>=2),
    tt REAL NOT NULL,
    ee REAL NOT NULL,
    bb REAL NOT NULL,
    te REAL NOT NULL,
    phi_phi REAL NOT NULL,
    PRIMARY KEY (prediction_sha256, solution, ell)
) WITHOUT ROWID;

-- END CMB

-- Accepted values and database task permutations.
-- BEGIN SEEDS
INSERT INTO workflow_identity VALUES
    (1, 1, 'production', 'c63005b5f75f84ee1b3107161196efc2e89a88fdab042426fcb0a99932df0804');

INSERT INTO histories VALUES
    ('instant'),
    ('matter');

INSERT INTO scale_factors VALUES
    (1.0),
    (2.0),
    (3.0),
    (4.5),
    (5.0),
    (6.0),
    (7.5),
    (15.0),
    (25.0);

INSERT INTO numerical_settings VALUES
    (1, 1e-10, 1e-11),
    (2, 1e-12, 1e-12);

INSERT INTO sectors VALUES
    ('scalar'),
    ('tensor');

INSERT INTO vacuum_windows VALUES
    (0.5),
    (0.75),
    (1.0);

INSERT INTO quadrature_levels VALUES
    (16),
    (32);

INSERT INTO physical_modes VALUES
    (1, 1e-05),
    (2, 1.2681107593694067e-05),
    (3, 1.608104898028453e-05),
    (4, 2.039255123384524e-05),
    (5, 2.5860013630631017e-05),
    (6, 3.279336152244271e-05),
    (7, 4.1585614582500304e-05),
    (8, 5.273516528705793e-05),
    (9, 6.687403049764221e-05),
    (10, 8.480367759645791e-05),
    (11, 0.00010754045599416259),
    (12, 0.00013637320931368977),
    (13, 0.00017293633402042617),
    (14, 0.0002),
    (15, 0.000219302425857204),
    (16, 0.00023621607006826784),
    (17, 0.000278099765785332),
    (18, 0.0002789901587924843),
    (19, 0.0003295097944884132),
    (20, 0.00035266130517049146),
    (21, 0.00038917754351527764),
    (22, 0.00044721359549995795),
    (23, 0.00045964994944000634),
    (24, 0.0005428835233189814),
    (25, 0.0005671163721897743),
    (26, 0.0006411890619161237),
    (27, 0.0007191663733883978),
    (28, 0.0007572958018829299),
    (29, 0.000894427190999916),
    (30, 0.0009119826158705033),
    (31, 0.0010563903801010016),
    (32, 0.001156494967543242),
    (33, 0.0012476819202269112),
    (34, 0.0014665637114981579),
    (35, 0.0014736125994561549),
    (36, 0.0017404548852330884),
    (37, 0.0018597652218515443),
    (38, 0.0020556170656043913),
    (39, 0.002358388287730975),
    (40, 0.0024278489240116695),
    (41, 0.0028674846577475483),
    (42, 0.002990697562442441),
    (43, 0.003386729784170889),
    (44, 0.003792535756953118),
    (45, 0.004),
    (46, 0.004809355398685445),
    (47, 0.006098795326704356),
    (48, 0.007733947972985649),
    (49, 0.009807502636946314),
    (50, 0.01243699961645545),
    (51, 0.01577149302790034),
    (52, 0.02),
    (53, 0.05),
    (54, 1e-07),
    (55, 1.15478198468946e-07),
    (56, 1.33352143216332e-07),
    (57, 1.53992652605949e-07),
    (58, 1.77827941003892e-07),
    (59, 2.05352502645715e-07),
    (60, 2.37137370566166e-07),
    (61, 2.73841963426436e-07),
    (62, 3.16227766016838e-07),
    (63, 3.65174127254838e-07),
    (64, 4.21696503428582e-07),
    (65, 4.86967525165863e-07),
    (66, 5.62341325190349e-07),
    (67, 6.49381631576211e-07),
    (68, 7.49894209332456e-07),
    (69, 8.65964323360065e-07),
    (70, 1e-06),
    (71, 1.15478198468946e-06),
    (72, 1.33352143216332e-06),
    (73, 1.53992652605949e-06),
    (74, 1.77827941003892e-06),
    (75, 2.05352502645715e-06),
    (76, 2.37137370566166e-06),
    (77, 2.73841963426436e-06),
    (78, 3.16227766016838e-06),
    (79, 3.65174127254838e-06),
    (80, 4.21696503428582e-06),
    (81, 4.86967525165863e-06),
    (82, 5.62341325190349e-06),
    (83, 6.49381631576211e-06),
    (84, 7.49894209332456e-06),
    (85, 8.65964323360065e-06),
    (86, 1.15478198468946e-05),
    (87, 1.33352143216332e-05),
    (88, 1.53992652605949e-05),
    (89, 1.77827941003892e-05),
    (90, 2.05352502645715e-05),
    (91, 2.37137370566166e-05),
    (92, 2.73841963426436e-05),
    (93, 3.16227766016838e-05),
    (94, 3.65174127254838e-05),
    (95, 4.21696503428582e-05),
    (96, 4.86967525165863e-05),
    (97, 5.62341325190349e-05),
    (98, 6.49381631576211e-05),
    (99, 7.49894209332456e-05),
    (100, 8.65964323360065e-05),
    (101, 0.0001),
    (102, 0.000115478198468946),
    (103, 0.000133352143216332),
    (104, 0.000153992652605949),
    (105, 0.000177827941003892),
    (106, 0.000205352502645715),
    (107, 0.000237137370566166),
    (108, 0.000273841963426436),
    (109, 0.000316227766016838),
    (110, 0.000365174127254838),
    (111, 0.000421696503428582),
    (112, 0.000486967525165863),
    (113, 0.000562341325190349),
    (114, 0.000649381631576211),
    (115, 0.000749894209332456),
    (116, 0.000865964323360065),
    (117, 0.001),
    (118, 0.00115478198468946),
    (119, 0.00133352143216332),
    (120, 0.00153992652605949),
    (121, 0.00177827941003892),
    (122, 0.00205352502645715),
    (123, 0.00237137370566166),
    (124, 0.00273841963426436),
    (125, 0.00316227766016838),
    (126, 0.00365174127254838),
    (127, 0.00421696503428582),
    (128, 0.00486967525165863),
    (129, 0.00562341325190349),
    (130, 0.00649381631576211),
    (131, 0.00749894209332456),
    (132, 0.00865964323360065),
    (133, 0.01),
    (134, 0.0115478198468946),
    (135, 0.0133352143216332),
    (136, 0.0153992652605949),
    (137, 0.0177827941003892),
    (138, 0.0205352502645715),
    (139, 0.0237137370566166),
    (140, 0.0273841963426436),
    (141, 0.0316227766016838),
    (142, 0.0365174127254838),
    (143, 0.0421696503428582),
    (144, 0.0486967525165863),
    (145, 0.0562341325190349),
    (146, 0.0649381631576211),
    (147, 0.0749894209332456),
    (148, 0.0865964323360065),
    (149, 0.1),
    (150, 0.115478198468946),
    (151, 0.133352143216332),
    (152, 0.153992652605949),
    (153, 0.177827941003892),
    (154, 0.205352502645715),
    (155, 0.237137370566166),
    (156, 0.273841963426436),
    (157, 0.316227766016838),
    (158, 0.365174127254838),
    (159, 0.421696503428582),
    (160, 0.486967525165863),
    (161, 0.562341325190349),
    (162, 0.649381631576211),
    (163, 0.749894209332456),
    (164, 0.865964323360065),
    (165, 1.0),
    (166, 1.15478198468946),
    (167, 1.33352143216332),
    (168, 1.53992652605949),
    (169, 1.77827941003892),
    (170, 2.05352502645715),
    (171, 2.37137370566166),
    (172, 2.73841963426436),
    (173, 3.16227766016838),
    (174, 3.65174127254838),
    (175, 4.21696503428582),
    (176, 4.86967525165863),
    (177, 5.62341325190349),
    (178, 6.49381631576211),
    (179, 7.49894209332456),
    (180, 8.65964323360065),
    (181, 10.0),
    (182, 11.5478198468946),
    (183, 13.3352143216332),
    (184, 15.3992652605949),
    (185, 17.7827941003892),
    (186, 20.5352502645715),
    (187, 23.7137370566166),
    (188, 27.3841963426436),
    (189, 31.6227766016838),
    (190, 36.5174127254838),
    (191, 42.1696503428582),
    (192, 48.6967525165863),
    (193, 56.2341325190349),
    (194, 64.9381631576211),
    (195, 74.9894209332456),
    (196, 86.5964323360065),
    (197, 100.0);

INSERT INTO background_configurations(history,factor,setting_id)
SELECT history,factor,setting_id FROM histories CROSS JOIN scale_factors
CROSS JOIN numerical_settings ORDER BY history,factor,setting_id;
INSERT INTO perturbation_tasks(background_id,mode_id,sector)
SELECT background_id,mode_id,sector FROM background_configurations
CROSS JOIN physical_modes CROSS JOIN sectors WHERE mode_id <= 53
ORDER BY background_id,mode_id,sector;
INSERT INTO gr_configurations(history,setting_id)
SELECT history,setting_id FROM histories CROSS JOIN numerical_settings
ORDER BY history,setting_id;

INSERT INTO gr_tasks(gr_configuration_id,mode_id,initial_depth)
SELECT gr_configuration_id,mode_id,100 FROM gr_configurations
CROSS JOIN physical_modes WHERE mode_id <= 53 ORDER BY gr_configuration_id,mode_id;

INSERT INTO gr_tasks(gr_configuration_id,mode_id,initial_depth)
SELECT gr_configuration_id,mode_id,200 FROM gr_configurations
CROSS JOIN physical_modes WHERE mode_id <= 53 ORDER BY gr_configuration_id,mode_id;

INSERT INTO gr_tasks(gr_configuration_id,mode_id,initial_depth)
SELECT gr_configuration_id,mode_id,400 FROM gr_configurations
CROSS JOIN physical_modes WHERE mode_id <= 53 ORDER BY gr_configuration_id,mode_id;

INSERT OR IGNORE INTO gr_tasks(gr_configuration_id,mode_id,initial_depth)
SELECT gr_configuration_id,mode_id,100 FROM gr_configurations
CROSS JOIN physical_modes ORDER BY gr_configuration_id,mode_id;

INSERT OR IGNORE INTO gr_tasks(gr_configuration_id,mode_id,initial_depth)
SELECT gr_configuration_id,mode_id,200 FROM gr_configurations
CROSS JOIN physical_modes ORDER BY gr_configuration_id,mode_id;

INSERT OR IGNORE INTO gr_tasks(gr_configuration_id,mode_id,initial_depth)
SELECT gr_configuration_id,mode_id,400 FROM gr_configurations
CROSS JOIN physical_modes ORDER BY gr_configuration_id,mode_id;
-- END SEEDS
COMMIT;
