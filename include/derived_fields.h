/* Fixed schema field order for canonical encodings, independent of struct
 * padding. */
static const field_t primordial_fields[] = {
    I(derived_primordial_t, abi),
    S(derived_primordial_t, name),
    S(derived_primordial_t, source_run),
    I(derived_primordial_t, run_id),
    I(derived_primordial_t, build_id),
    S(derived_primordial_t, design_sha256),
    S(derived_primordial_t, writer_sha256),
    S(derived_primordial_t, worker_sha256),
    S(derived_primordial_t, writer_source_sha256),
    S(derived_primordial_t, writer_system),
    S(derived_primordial_t, catalog_sha256),
    S(derived_primordial_t, reader_sha256),
    S(derived_primordial_t, reader_source_sha256),
    I(derived_primordial_t, spectrum_abi),
    I(derived_primordial_t, history),
    D(derived_primordial_t, factor),
    D(derived_primordial_t, window),
    D(derived_primordial_t, lower_factor),
    D(derived_primordial_t, upper_factor),
    D(derived_primordial_t, normalization),
    D(derived_primordial_t, tilt),
    D(derived_primordial_t, raw_scalar_pivot),
    D(derived_primordial_t, raw_tensor_pivot),
    D(derived_primordial_t, quadrature_change),
    D(derived_primordial_t, tolerance_change),
    D(derived_primordial_t, depth_change),
    I(derived_primordial_t, gr_modes),
    I(derived_primordial_t, modes),
    I(derived_primordial_t, node_count),
    I(derived_primordial_t, dependency_count),
    S(derived_primordial_t, dependency_sha256),
    S(derived_primordial_t, data_sha256),
};

static const char primordial_insert[] =
    "INSERT INTO "
    "derived_primordial(abi,name,source_run,run_id,build_id,design_sha256,"
    "writer_sha256,worker_sha256,writer_source_sha256,writer_system,catalog_"
    "sha256,reader_sha256,reader_source_sha256,spectrum_abi,history,factor,"
    "window,lower_factor,upper_factor,normalization,tilt,raw_scalar_pivot,raw_"
    "tensor_pivot,quadrature_change,tolerance_change,depth_change,gr_modes,lqc_"
    "modes,node_count,dependency_count,dependency_sha256,data_sha256,record_"
    "sha256) "
    "VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)";

static const char primordial_select[] =
    "SELECT "
    "abi,name,source_run,run_id,build_id,design_sha256,writer_sha256,worker_"
    "sha256,writer_source_sha256,writer_system,catalog_sha256,reader_sha256,"
    "reader_source_sha256,spectrum_abi,history,factor,window,lower_factor,"
    "upper_factor,normalization,tilt,raw_scalar_pivot,raw_tensor_pivot,"
    "quadrature_change,tolerance_change,depth_change,gr_modes,lqc_modes,node_"
    "count,dependency_count,dependency_sha256,data_sha256,record_sha256 FROM "
    "derived_primordial WHERE name=?";

static const char primordial_row_insert[] =
    "INSERT INTO "
    "derived_primordial_rows(name,node,k_mpc,scalar,tensor,gr_scalar,gr_tensor)"
    " VALUES(?,?,?,?,?,?,?)";

static const char primordial_row_select[] =
    "SELECT node,k_mpc,scalar,tensor,gr_scalar,gr_tensor FROM "
    "derived_primordial_rows WHERE name=? ORDER BY node";

static const field_t angular_fields[] = {
    I(derived_angular_t, abi),
    S(derived_angular_t, name),
    S(derived_angular_t, primordial_name),
    S(derived_angular_t, primordial_record_sha256),
    S(derived_angular_t, primordial_data_sha256),
    I(derived_angular_t, transfer_id),
    S(derived_angular_t, bank_sha256),
    S(derived_angular_t, origin),
    S(derived_angular_t, producer),
    S(derived_angular_t, provider_source_sha256),
    S(derived_angular_t, reader_sha256),
    S(derived_angular_t, reader_source_sha256),
    I(derived_angular_t, angular_abi),
    I(derived_angular_t, bank_abi),
    S(derived_angular_t, convention),
    I(derived_angular_t, ell_max),
    I(derived_angular_t, node_count),
    D(derived_angular_t, k_min),
    D(derived_angular_t, k_max),
    D(derived_angular_t, hubble),
    D(derived_angular_t, baryon_density),
    D(derived_angular_t, dark_matter_density),
    D(derived_angular_t, optical_depth),
    D(derived_angular_t, neutrino_mass),
    D(derived_angular_t, neutrino_number),
    D(derived_angular_t, curvature),
    D(derived_angular_t, scalar_amplitude),
    D(derived_angular_t, temperature),
    D(derived_angular_t, max_grid_change),
    S(derived_angular_t, data_sha256),
};

static const char angular_insert[] =
    "INSERT INTO "
    "derived_angular(abi,name,primordial_name,primordial_record_sha256,"
    "primordial_data_sha256,transfer_id,bank_sha256,origin,producer,provider_"
    "source_sha256,reader_sha256,reader_source_sha256,angular_abi,bank_abi,"
    "convention,ell_max,node_count,k_min,k_max,hubble,baryon_density,dark_"
    "matter_density,optical_depth,neutrino_mass,neutrino_number,curvature,"
    "scalar_amplitude,temperature,max_grid_change,data_sha256,record_sha256) "
    "VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)";

static const char angular_select[] =
    "SELECT "
    "abi,name,primordial_name,primordial_record_sha256,primordial_data_sha256,"
    "transfer_id,bank_sha256,origin,producer,provider_source_sha256,reader_"
    "sha256,reader_source_sha256,angular_abi,bank_abi,convention,ell_max,node_"
    "count,k_min,k_max,hubble,baryon_density,dark_matter_density,optical_depth,"
    "neutrino_mass,neutrino_number,curvature,scalar_amplitude,temperature,max_"
    "grid_change,data_sha256,record_sha256 FROM derived_angular WHERE name=?";

static const char angular_row_insert[] =
    "INSERT INTO "
    "derived_angular_rows(name,ell,lqc_cl_tt,lqc_cl_ee,lqc_cl_bb,lqc_cl_te,gr_"
    "cl_tt,gr_cl_ee,gr_cl_bb,gr_cl_te,lqc_dl_tt,lqc_dl_ee,lqc_dl_bb,lqc_dl_te,"
    "gr_dl_tt,gr_dl_ee,gr_dl_bb,gr_dl_te,lqc_grid_change,gr_grid_change,model_"
    "change) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)";

static const char angular_row_select[] =
    "SELECT "
    "ell,lqc_cl_tt,lqc_cl_ee,lqc_cl_bb,lqc_cl_te,gr_cl_tt,gr_cl_ee,gr_cl_bb,gr_"
    "cl_te,lqc_dl_tt,lqc_dl_ee,lqc_dl_bb,lqc_dl_te,gr_dl_tt,gr_dl_ee,gr_dl_bb,"
    "gr_dl_te,lqc_grid_change,gr_grid_change,model_change FROM "
    "derived_angular_rows WHERE name=? ORDER BY ell";
