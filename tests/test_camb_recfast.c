#include <camb/camb_recfast.h>
#include <cmb/cmb_history.h>
#include <helpers/real_io.h>
#include <helpers/test_cases.h>

static const cmb_cosmology_t reference_model = {.hubble = REAL_C(67.4),
                                                .omega_b = REAL_C(.0224),
                                                .omega_c = REAL_C(.12),
                                                .tau = REAL_C(.054),
                                                .sum_mnu = REAL_C(.06),
                                                .neff = REAL_C(3.046),
                                                .helium_y = REAL_C(.245),
                                                .temperature = REAL_C(2.7255),
                                                .accuracy = 2.};
enum { history_samples = 4001 };

static int mismatch(size_t node, const char* name, real_t actual, real_t reference, real_t tolerance) {
  real_t error = real_fabs(actual / reference - 1.);
  if (real_isfinite(error) && error <= tolerance) return 0;
  fprintf(stderr, "node %zu %s expected %s, got %s (relative error %s)\n", node, name, REAL_TEXT(reference),
          REAL_TEXT(actual), REAL_TEXT(error));
  return 1;
}

static int thermal_history(void) {
  /* CAMB 1.6.6 GetBackgroundThermalEvolution, tests/reference/camb166.ini,
   * sampled at the listed conformal times in Mpc. These are inputs to CAMB,
   * independent of the current redshift-to-time mapping.
   * The first entries exercise the optically thick transmission cutoff. */
  static const struct {
    size_t index;
    real_t eta_mpc, xe, opacity, visibility, sound_speed2, temperature_k;
  } reference[] = {
      {0, REAL_C(42.9605583652255), REAL_C(1.1634190443313754), REAL_C(45.330788599485544),
       REAL_C(4.5330788599485546E-29), REAL_C(7.06991628987882E-09), REAL_C(27255.00000437358)},
      {300, REAL_C(86.0127481495702), REAL_C(1.0817095221656876), REAL_C(9.127812470914588),
       REAL_C(9.127812470914589E-30), REAL_C(3.1703624386843464E-09), REAL_C(12683.69124756632)},
      {500, REAL_C(133.248040759241), REAL_C(1.0807585171273497), REAL_C(3.288900160418885),
       REAL_C(3.288900160418886E-30), REAL_C(1.903055644339831E-09), REAL_C(7616.906842709683)},
      {630, REAL_C(174.875705287895), REAL_C(1.0404650319114401), REAL_C(1.631707804829765),
       REAL_C(1.631707804829765E-30), REAL_C(1.242255968394154E-09), REAL_C(5467.955632372178)},
      {762, REAL_C(228.008458641643), REAL_C(0.8651159558867318), REAL_C(0.6920743648555042),
       REAL_C(4.454632090779667E-08), REAL_C(7.677546292497426E-10), REAL_C(3905.3182261989423)},
      {800, REAL_C(245.609567747916), REAL_C(0.5602071840811056), REAL_C(0.3692067640476914),
       REAL_C(0.00024275487420901478), REAL_C(5.713944267196884E-10), REAL_C(3544.6820868356185)},
      {850, REAL_C(270.487634538037), REAL_C(0.2127111690969371), REAL_C(0.10863699961108862),
       REAL_C(0.016587905007836017), REAL_C(3.8263756787441524E-10), REAL_C(3120.3878208896544)},
      {870, REAL_C(281.01023303634), REAL_C(0.12781047898672737), REAL_C(0.05894683990911523),
       REAL_C(0.021241968705373763), REAL_C(3.364001767147976E-10), REAL_C(2965.2378982997297)},
      {900, REAL_C(297.431455722974), REAL_C(0.05299646623371417), REAL_C(0.020974947095446228),
       REAL_C(0.013872915554216245), REAL_C(2.8970917650215965E-10), REAL_C(2746.8197675100714)},
      {1000, REAL_C(358.036270774364), REAL_C(0.0029116391294093076), REAL_C(0.000692029319372083),
       REAL_C(0.0006318268431914438), REAL_C(2.1364985457693877E-10), REAL_C(2126.384364589663)},
      {1200, REAL_C(510.172817428975), REAL_C(0.0006230378592894795), REAL_C(5.34032092764477E-05),
       REAL_C(5.0176357212306564E-05), REAL_C(1.2758643360570274E-10), REAL_C(1257.554297386786)},
      {1500, REAL_C(836.851126536955), REAL_C(0.00034914986867697165), REAL_C(6.481324401425341E-06),
       REAL_C(6.129052156921332E-06), REAL_C(5.5715196465916946E-11), REAL_C(519.447013547953)},
      {2000, REAL_C(1778.97399580345), REAL_C(0.0002457129436782395), REAL_C(3.562417671616165E-07),
       REAL_C(3.374440386965687E-07), REAL_C(8.424403032024387E-12), REAL_C(70.19463228739824)},
      {2400, REAL_C(2805.5964587186), REAL_C(0.0002177782971831799), REAL_C(6.098169180143093E-08),
       REAL_C(5.7773202920499095E-08), REAL_C(1.8461108254519453E-12), REAL_C(14.964503228199728)},
      {2910, REAL_C(4909.98527638371), REAL_C(0.047380581974904856), REAL_C(1.6302981995716585E-06),
       REAL_C(1.5447634039050176E-06), REAL_C(2.3716245172021586E-13), REAL_C(1.9029377070325955)},
      {2950, REAL_C(5126.43731431552), REAL_C(0.525934204442404), REAL_C(1.5352704154752493E-05),
       REAL_C(1.4569372074854178E-05), REAL_C(2.0147579276657168E-13), REAL_C(1.6160838867449474)},
      {3200, REAL_C(6697.22457223163), REAL_C(1.0843740052298598), REAL_C(1.1326614084329126E-05),
       REAL_C(1.1060315942396188E-05), REAL_C(7.249325499876692E-14), REAL_C(0.5807323943992161)},
      {3999, REAL_C(14141.3084113416), REAL_C(1.1634190419947663), REAL_C(4.551752380340979E-07),
       REAL_C(4.5517334669040357E-07), REAL_C(2.7299141831054396E-15), REAL_C(0.021846649315253937)},
  };
  const real_t thermal_tolerance = REAL_C(2.e-6);
  const real_t reference_start = REAL_C(.001);
  const real_t maximum_k = data.cmb_history.initial_k_eta / reference_start;
  cmb_history_t history = {0};
  if (cmb_history_build_early(&reference_model, history_samples, data.cmb_history.minimum_initial_a,
                              data.cmb_history.early_prefix_count, &history))
    return 1;
  int failure = cmb_history_set_mode_range(&history, maximum_k, reference_model.accuracy);
  for (size_t j = 0; !failure && j < sizeof reference / sizeof *reference; ++j) {
    size_t i = reference[j].index;
    cmb_ionization_t point;
    failure =
        cmb_ionization_at(&history, reference[j].eta_mpc, &point) ||
        mismatch(i, "xe", point.xe, reference[j].xe, thermal_tolerance) ||
        mismatch(i, "opacity", point.opacity, reference[j].opacity, thermal_tolerance) ||
        mismatch(i, "visibility", point.opacity * point.transmission, reference[j].visibility, thermal_tolerance) ||
        mismatch(i, "sound speed squared", point.baryon_sound_speed2, reference[j].sound_speed2, thermal_tolerance) ||
        mismatch(i, "gas temperature", point.baryon_temperature, reference[j].temperature_k, thermal_tolerance);
  }
  cmb_history_release(&history);
  return failure;
}

static int helium_channels(void) {
  /* Independent CAMB runs with RECFAST_Heswitch = 0 through 6. The first
   * disables Hswitch and changes the hydrogen fudge. The last modifies
   * the two Gaussians and both fudge inputs. */
  static const size_t nodes[] = {620, 700, 850, 1000};
  static const real_t electrons[][sizeof nodes / sizeof *nodes] = {
      {REAL_C(1.0568637376614218), REAL_C(1.0242217220224052), REAL_C(0.21454943757164718),
       REAL_C(0.002810926844443155)},
      {REAL_C(1.0568637376614218), REAL_C(1.0242217220224052), REAL_C(0.21269898046448354),
       REAL_C(0.0029116369678414515)},
      {REAL_C(1.052836922173623), REAL_C(0.9988485620492653), REAL_C(0.2127111690957147),
       REAL_C(0.0029116391293970605)},
      {REAL_C(1.0492816289298303), REAL_C(1.0125133360054162), REAL_C(0.2127104804102022),
       REAL_C(0.0029116390050096305)},
      {REAL_C(1.0492816289298303), REAL_C(1.009820394458486), REAL_C(0.21271111467911027),
       REAL_C(0.0029116395922273953)},
      {REAL_C(1.0463735946761932), REAL_C(0.9988485574353646), REAL_C(0.2127111690970513),
       REAL_C(0.002911639129410562)},
      {REAL_C(1.0479518554708531), REAL_C(0.9988507154353949), REAL_C(0.21371373456155635),
       REAL_C(0.0028575070912201816)},
  };
  const real_t tolerance = REAL_C(2.e-6);
  _Static_assert(sizeof electrons / sizeof *electrons == CAMB_HE_BOTH_CONTINUUM + 1, "Missing helium switch");
  for (size_t channel = CAMB_HE_PEEBLES; channel <= CAMB_HE_BOTH_CONTINUUM; ++channel) {
    camb_recfast_options_t options = camb_recfast_defaults();
    options.helium_switch = (camb_recfast_helium_t)channel;
    if (channel == CAMB_HE_PEEBLES) {
      options.hydrogen_correction = 0;
      options.hydrogen_fudge = REAL_C(1.18);
    } else if (channel == CAMB_HE_BOTH_CONTINUUM) {
      options.hydrogen_fudge = REAL_C(1.17);
      options.helium_fudge = REAL_C(.9);
      options.amplitude[0] = -REAL_C(.07);
      options.amplitude[1] = REAL_C(.04);
      options.center[0] = REAL_C(7.3);
      options.center[1] = REAL_C(6.8);
      options.width[0] = REAL_C(.19);
      options.width[1] = .25;
    }
    cmb_cosmology_t cosmology = reference_model;
    cosmology.recfast = &options;
    cmb_history_t history = {0};
    if (cmb_history_build(&cosmology, history_samples, &history)) return 1;
    int failure = 0;
    for (size_t j = 0; j < sizeof nodes / sizeof *nodes; ++j)
      failure |= mismatch(nodes[j], "xe", history.thermo[nodes[j]].xe, electrons[channel][j], tolerance);
    cmb_history_release(&history);
    if (failure) {
      fprintf(stderr, "Failed RECFAST_Heswitch %zu\n", channel);
      return 1;
    }
  }
  return 0;
}

static int epochs(void) {
  /* CAMB 1.6.6 derived parameters for the massless-neutrino reference.
   * In particular, changing the output grid and adding reionization must
   * leave the pre-reionization epochs unchanged. */
  const size_t sparse_nodes = 401;
  const real_t reference_z_star = REAL_C(1089.8610), reference_z_drag = REAL_C(1059.9857);
  const real_t reference_r_star = REAL_C(144.41749), reference_r_drag = REAL_C(147.06761);
  const real_t reference_theta_star = REAL_C(.010396274614633754), reference_k_d = REAL_C(.14092433);
  const real_t epoch_tolerance = REAL_C(5.e-7), angle_tolerance = REAL_C(5.e-8);
  cmb_cosmology_t model = reference_model;
  cmb_history_t sparse = {0}, dense = {0};
  int rc = 1;
  model.sum_mnu = 0.;
  model.tau = 0.;
  if (cmb_history_build(&model, sparse_nodes, &sparse)) goto done;
  model.tau = reference_model.tau;
  if (cmb_history_build(&model, history_samples, &dense)) goto done;
  if (dense.recombination_z_star != sparse.recombination_z_star ||
      dense.recombination_z_drag != sparse.recombination_z_drag ||
      dense.recombination_theta_star != sparse.recombination_theta_star ||
      dense.recombination_k_d_mpc_inv != sparse.recombination_k_d_mpc_inv)
    goto done;
  rc = mismatch(history_samples, "z_star", dense.recombination_z_star, reference_z_star, epoch_tolerance) ||
       mismatch(history_samples, "z_drag", dense.recombination_z_drag, reference_z_drag, epoch_tolerance) ||
       mismatch(history_samples, "r_star", dense.recombination_r_star_mpc, reference_r_star, epoch_tolerance) ||
       mismatch(history_samples, "r_drag", dense.recombination_r_drag_mpc, reference_r_drag, epoch_tolerance) ||
       mismatch(history_samples, "theta_star", dense.recombination_theta_star, reference_theta_star, angle_tolerance) ||
       mismatch(history_samples, "k_d", dense.recombination_k_d_mpc_inv, reference_k_d, epoch_tolerance);
done:
  cmb_history_release(&sparse);
  cmb_history_release(&dense);
  return rc;
}

static int pure_hydrogen(void) {
  cmb_cosmology_t cosmology = reference_model;
  cosmology.helium_y = 0.;
  cosmology.tau = 0.;
  cmb_history_t history = {0};
  if (cmb_history_build(&cosmology, history_samples, &history)) return 1;
  int failed = history.thermo[0].xe != 1.;
  for (size_t i = 0; i < history.count; ++i) failed |= !(history.thermo[i].xe > 0. && history.thermo[i].xe <= 1.);
  cmb_history_release(&history);
  return failed;
}

static int invalid_inputs(void) {
  camb_recfast_options_t options = camb_recfast_defaults();
  if (camb_recfast_options_valid(NULL) || !camb_recfast_options_valid(&options)) return 1;
  options.width[0] = 0.;
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.hydrogen_fudge = 0.;
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.helium_switch = (camb_recfast_helium_t)(CAMB_HE_BOTH_CONTINUUM + 1);
  if (camb_recfast_options_valid(&options)) return 1;
  options = camb_recfast_defaults();
  options.amplitude[1] = NAN;
  return camb_recfast_options_valid(&options);
}

int main(int argc, char** argv) {
  const test_case_t cases[] = {TEST_CASE(thermal_history), TEST_CASE(helium_channels), TEST_CASE(pure_hydrogen),
                               TEST_CASE(epochs), TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof *cases);
}
