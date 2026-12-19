#include "prob.H"
#include <fstream>
#include <iomanip>

namespace {
// Stoichiometric H2-air mole fractions: 2 H2 + (O2 + 3.76 N2)
void
fresh_molefrac(amrex::Real X[NUM_SPECIES])
{
  for (int n = 0; n < NUM_SPECIES; n++) {
    X[n] = 0.0;
  }
  const amrex::Real tot = 2.0 + 1.0 + 3.76;
  X[H2_ID] = 2.0 / tot;
  X[O2_ID] = 1.0 / tot;
  X[N2_ID] = 3.76 / tot;
}
} // namespace

void
pc_prob_close()
{
}

extern "C" {
void
amrex_probinit(
  const int* /*init*/,
  const int* /*name*/,
  const int* /*namelen*/,
  const amrex::Real* /*problo*/,
  const amrex::Real* /*probhi*/)
{
  auto& pp = *PeleC::h_prob_parm_device;
  {
    amrex::ParmParse ppr("prob");
    ppr.query("p_amb", pp.p_amb);
    ppr.query("T_amb", pp.T_amb);
    ppr.query("p0_inj", pp.p0_inj);
    ppr.query("T0_inj", pp.T0_inj);
    ppr.query("slot_width", pp.slot_width);
    ppr.query("slot_period", pp.slot_period);
    ppr.query("t_inj_start", pp.t_inj_start);
    ppr.query("layer_height", pp.layer_height);
    ppr.query("ign_xlo", pp.ign_xlo);
    ppr.query("ign_xhi", pp.ign_xhi);
    ppr.query("n2_xlo", pp.n2_xlo);
    ppr.query("n2_xhi", pp.n2_xhi);
    ppr.query("patch_height", pp.patch_height);
    ppr.query("p_ign", pp.p_ign);
    ppr.query("T_ign", pp.T_ign);
    ppr.query("thermicity_grad", pp.thermicity_grad);
    ppr.query("max_thermicity_lev", pp.max_thermicity_lev);
  }

  auto eos = pele::physics::PhysicsType::eos();
  amrex::Real X[NUM_SPECIES];
  amrex::Real Y[NUM_SPECIES];

  // Fresh mixture
  fresh_molefrac(X);
  eos.X2Y(X, Y);
  for (int n = 0; n < NUM_SPECIES; n++) {
    pp.Y_fresh[n] = Y[n];
  }

  // Air (O2:N2 = 1:3.76)
  for (int n = 0; n < NUM_SPECIES; n++) {
    X[n] = 0.0;
  }
  X[O2_ID] = 1.0 / 4.76;
  X[N2_ID] = 3.76 / 4.76;
  eos.X2Y(X, Y);
  for (int n = 0; n < NUM_SPECIES; n++) {
    pp.Y_air[n] = Y[n];
  }

  // Burnt gas of complete combustion: 2 H2O + 3.76 N2
  for (int n = 0; n < NUM_SPECIES; n++) {
    X[n] = 0.0;
  }
  X[H2O_ID] = 2.0 / 5.76;
  X[N2_ID] = 3.76 / 5.76;
  eos.X2Y(X, Y);
  for (int n = 0; n < NUM_SPECIES; n++) {
    pp.Y_burnt[n] = Y[n];
  }

  // Pure N2
  for (int n = 0; n < NUM_SPECIES; n++) {
    pp.Y_n2[n] = 0.0;
  }
  pp.Y_n2[N2_ID] = 1.0;

  // gamma and cp of the fresh mixture at the injection stagnation state
  {
    amrex::Real Yf[NUM_SPECIES];
    for (int n = 0; n < NUM_SPECIES; n++) {
      Yf[n] = pp.Y_fresh[n];
    }
    amrex::Real rho = 0.0;
    amrex::Real e = 0.0;
    eos.PYT2RE(pp.p0_inj, Yf, pp.T0_inj, rho, e);
    amrex::Real cs = 0.0;
    eos.RTY2Cs(rho, pp.T0_inj, Yf, cs);
    const amrex::Real Rmix = pp.p0_inj / (rho * pp.T0_inj);
    pp.gamma_inj = cs * cs * rho / pp.p0_inj;
    pp.cp_inj = pp.gamma_inj * Rmix / (pp.gamma_inj - 1.0);
  }

  const amrex::Real g = pp.gamma_inj;
  amrex::Print() << "RDE2D: injection p0 = " << pp.p0_inj / 1e6
                 << " bar, T0 = " << pp.T0_inj << " K, gamma = " << g
                 << ", p_cr = "
                 << pp.p0_inj * std::pow(2.0 / (g + 1.0), g / (g - 1.0)) / 1e6
                 << " bar, slots " << pp.slot_width * 10 << " mm every "
                 << pp.slot_period * 10 << " mm\n";
}
}

// Wall-pressure probes on the injector plane, written every coarse step to
// probes.dat (time [s], p [bar] at each probe). The detonation passing a probe
// gives a pressure spike; the spike frequency f gives the wave speed
// D = f * L / n_waves, as in Peng & Deiterding (operation frequency).
// MPI/GPU-safe: each probe value is a ParReduce over the local boxes followed
// by an MPI max-reduction across ranks.
void
PeleC::problem_post_timestep()
{
  if (level != 0) {
    return;
  }

  static bool initialised = false;
  static amrex::Vector<amrex::Real> probe_x{0.5, 7.5, 14.5, 21.5};
  static amrex::Real probe_y = 0.05;
  if (!initialised) {
    amrex::ParmParse ppr("prob");
    ppr.queryarr("probe_x", probe_x);
    ppr.query("probe_y", probe_y);
  }

  const amrex::MultiFab& S = get_new_data(State_Type);
  const amrex::Real time = state[State_Type].curTime();
  const auto dx = geom.CellSizeArray();
  const auto plo = geom.ProbLoArray();
  auto const& sa = S.const_arrays();

  amrex::Vector<amrex::Real> pvals(probe_x.size(), 0.0);
  for (int m = 0; m < static_cast<int>(probe_x.size()); m++) {
    const int ip = static_cast<int>(std::floor((probe_x[m] - plo[0]) / dx[0]));
    const int jp = static_cast<int>(std::floor((probe_y - plo[1]) / dx[1]));
    amrex::Real pmax = amrex::ParReduce(
      amrex::TypeList<amrex::ReduceOpMax>{}, amrex::TypeList<amrex::Real>{}, S,
      amrex::IntVect(0),
      [=] AMREX_GPU_DEVICE(int b, int i, int j, int k) noexcept
      -> amrex::GpuTuple<amrex::Real> {
        if (i != ip || j != jp) {
          return {amrex::Real(-1.0)};
        }
        auto eos = pele::physics::PhysicsType::eos();
        const amrex::Real rho = sa[b](i, j, k, URHO);
        amrex::Real Y[NUM_SPECIES];
        for (int n = 0; n < NUM_SPECIES; n++) {
          Y[n] = sa[b](i, j, k, UFS + n) / rho;
        }
        amrex::Real T = sa[b](i, j, k, UTEMP);
        amrex::Real p = 0.0;
        eos.RYET2P(rho, Y, sa[b](i, j, k, UEINT) / rho, T, p);
        return {p};
      });
    amrex::ParallelDescriptor::ReduceRealMax(pmax);
    pvals[m] = pmax;
  }

  if (amrex::ParallelDescriptor::IOProcessor()) {
    std::ofstream ofs("probes.dat", std::ios::app);
    if (!initialised) {
      ofs << "# time_s";
      for (const auto xp : probe_x) {
        ofs << " p_bar@x=" << xp << "cm";
      }
      ofs << "\n";
    }
    ofs << std::setprecision(10) << time;
    for (const auto pv : pvals) {
      ofs << " " << pv / 1.0e6;
    }
    ofs << "\n";
  }
  initialised = true;
}

void
PeleC::problem_post_init()
{
}

void
PeleC::problem_post_restart()
{
}
