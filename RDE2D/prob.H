#ifndef PROB_H
#define PROB_H

#include <AMReX_Print.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Geometry.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_REAL.H>
#include <AMReX_GpuMemory.H>

#include "mechanism.H"

#include "PeleC.H"
#include "IndexDefines.H"
#include "Constants.H"
#include "PelePhysics.H"
#include "Tagging.H"

#include "ProblemSpecificFunctions.H"
#include "prob_parm.H"

// Fill one cell with a gas at rest-frame velocity (u, v), pressure p,
// temperature T and mass fractions Y.
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
rde_set_state(
  amrex::Real s[NVAR],
  const amrex::Real p,
  const amrex::Real T,
  const amrex::Real u,
  const amrex::Real v,
  const amrex::Real Y[NUM_SPECIES])
{
  auto eos = pele::physics::PhysicsType::eos();
  amrex::Real rho = 0.0;
  amrex::Real e = 0.0;
  eos.PYT2RE(p, Y, T, rho, e);
  s[URHO] = rho;
  s[UMX] = rho * u;
  s[UMY] = rho * v;
  s[UMZ] = 0.0;
  s[UEINT] = rho * e;
  s[UEDEN] = rho * (e + 0.5 * (u * u + v * v));
  s[UTEMP] = T;
  for (int n = 0; n < NUM_SPECIES; n++) {
    s[UFS + n] = rho * Y[n];
  }
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void
pc_initdata(
  int i,
  int j,
  int k,
  amrex::Array4<amrex::Real> const& state,
  amrex::GeometryData const& geomdata,
  ProbParmDevice const& pp)
{
  const amrex::Real* prob_lo = geomdata.ProbLo();
  const amrex::Real* dx = geomdata.CellSize();
  const amrex::Real x = prob_lo[0] + (i + 0.5) * dx[0];
  const amrex::Real y = prob_lo[1] + (j + 0.5) * dx[1];

  amrex::Real Y[NUM_SPECIES];
  amrex::Real p = pp.p_amb;
  amrex::Real T = pp.T_amb;

  const bool in_patch_band = (y < pp.patch_height);
  if (in_patch_band && x >= pp.ign_xlo && x < pp.ign_xhi) {
    // Ignition: hot, high-pressure burnt gas
    for (int n = 0; n < NUM_SPECIES; n++) {
      Y[n] = pp.Y_burnt[n];
    }
    p = pp.p_ign;
    T = pp.T_ign;
  } else if (in_patch_band && x >= pp.n2_xlo && x < pp.n2_xhi) {
    // Inert nitrogen: stops the detonation running in +x
    for (int n = 0; n < NUM_SPECIES; n++) {
      Y[n] = pp.Y_n2[n];
    }
  } else if (y < pp.layer_height) {
    // Fresh stoichiometric H2-air layer
    for (int n = 0; n < NUM_SPECIES; n++) {
      Y[n] = pp.Y_fresh[n];
    }
  } else {
    // Air
    for (int n = 0; n < NUM_SPECIES; n++) {
      Y[n] = pp.Y_air[n];
    }
  }

  amrex::Real s[NVAR] = {0.0};
  rde_set_state(s, p, T, 0.0, 0.0, Y);
  for (int n = 0; n < NVAR; n++) {
    state(i, j, k, n) = 0.0;
  }
  state(i, j, k, URHO) = s[URHO];
  state(i, j, k, UMX) = s[UMX];
  state(i, j, k, UMY) = s[UMY];
  state(i, j, k, UMZ) = s[UMZ];
  state(i, j, k, UEINT) = s[UEINT];
  state(i, j, k, UEDEN) = s[UEDEN];
  state(i, j, k, UTEMP) = s[UTEMP];
  for (int n = 0; n < NUM_SPECIES; n++) {
    state(i, j, k, UFS + n) = s[UFS + n];
  }
}

// Boundary conditions (both y faces are "Hard" in the inputs; x is periodic).
//  y-lo: discrete micro-nozzle injectors (Peng & Deiterding Sec. 4.3):
//        p_w >= p0          -> blocked: reflecting wall (PeleC default s_ext)
//        p_cr < p_w < p0    -> subsonic inflow at p = p_w
//        p_w <= p_cr        -> choked (sonic) inflow at p = p_cr
//        between slots       -> wall
//  y-hi: hybrid outflow: extrapolate; if subsonic, impose p = p_amb.
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void
bcnormal(
  const amrex::Real x[AMREX_SPACEDIM],
  const amrex::Real s_int[NVAR],
  amrex::Real s_ext[NVAR],
  const int idir,
  const int sgn,
  const amrex::Real time,
  amrex::GeometryData const& /*geomdata*/,
  ProbParmDevice const& pp,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& /*turb_fluc*/)
{
  if (idir != 1) {
    return;
  }

  auto eos = pele::physics::PhysicsType::eos();
  const amrex::Real rho_i = s_int[URHO];
  amrex::Real Y_i[NUM_SPECIES];
  for (int n = 0; n < NUM_SPECIES; n++) {
    Y_i[n] = s_int[UFS + n] / rho_i;
  }
  const amrex::Real e_i = s_int[UEINT] / rho_i;
  amrex::Real T_i = s_int[UTEMP];
  amrex::Real p_i = 0.0;
  eos.RYET2P(rho_i, Y_i, e_i, T_i, p_i);

  if (sgn == 1) {
    // ---------------- injector plane (y-lo) ----------------
    const amrex::Real xs = x[0] - pp.slot_period * std::floor(x[0] / pp.slot_period);
    const bool in_slot = (xs < pp.slot_width);
    if (!in_slot || time < pp.t_inj_start || p_i >= pp.p0_inj) {
      return; // wall (reflected state already in s_ext)
    }
    const amrex::Real g = pp.gamma_inj;
    const amrex::Real p_cr =
      pp.p0_inj * std::pow(2.0 / (g + 1.0), g / (g - 1.0));
    amrex::Real p_b;
    amrex::Real T_b;
    if (p_i <= p_cr) {
      p_b = p_cr;
      T_b = pp.T0_inj * 2.0 / (g + 1.0);
    } else {
      p_b = p_i;
      T_b = pp.T0_inj * std::pow(p_b / pp.p0_inj, (g - 1.0) / g);
    }
    const amrex::Real v_b =
      std::sqrt(amrex::max<amrex::Real>(0.0, 2.0 * pp.cp_inj * (pp.T0_inj - T_b)));
    amrex::Real Y[NUM_SPECIES];
    for (int n = 0; n < NUM_SPECIES; n++) {
      Y[n] = pp.Y_fresh[n];
    }
    rde_set_state(s_ext, p_b, T_b, 0.0, v_b, Y);
  } else {
    // ---------------- outlet (y-hi) ----------------
    const amrex::Real u_i = s_int[UMX] / rho_i;
    const amrex::Real v_i = s_int[UMY] / rho_i;
    amrex::Real cs = 0.0;
    eos.RTY2Cs(rho_i, T_i, Y_i, cs);
    if (v_i >= cs) {
      // supersonic outflow: extrapolate everything
      for (int n = 0; n < NVAR; n++) {
        s_ext[n] = s_int[n];
      }
    } else {
      // subsonic: impose ambient pressure, extrapolate T, Y, velocity
      rde_set_state(s_ext, pp.p_amb, T_i, u_i, v_i, Y_i);
    }
  }
}

// Thermicity (Peng & Deiterding 2025, Eq. 9), in 1/s:
//   sigma_dot = sum_k ( Wbar/W_k - h_k/(cp T) ) dY_k/dt
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
rde_thermicity(
  amrex::Array4<amrex::Real const> const& s, const int i, const int j, const int k)
{
  auto eos = pele::physics::PhysicsType::eos();
  const amrex::Real rho = s(i, j, k, URHO);
  const amrex::Real T = s(i, j, k, UTEMP);
  amrex::Real Y[NUM_SPECIES];
  for (int n = 0; n < NUM_SPECIES; n++) {
    Y[n] = s(i, j, k, UFS + n) / rho;
  }
  amrex::Real wdot[NUM_SPECIES]; // mass production rates [g/cm^3/s]
  eos.RTY2WDOT(rho, T, Y, wdot);
  amrex::Real hk[NUM_SPECIES]; // [erg/g]
  eos.T2Hi(T, hk);
  amrex::Real cp = 0.0;
  eos.TY2Cp(T, Y, cp);
  amrex::Real Wbar = 0.0;
  eos.Y2WBAR(Y, Wbar);
  amrex::Real mw[NUM_SPECIES];
  eos.molecular_weight(mw);
  amrex::Real sig = 0.0;
  for (int n = 0; n < NUM_SPECIES; n++) {
    sig += (Wbar / mw[n] - hk[n] / (cp * T)) * wdot[n] / rho;
  }
  return sig;
}

struct RDEProblemFunctions : public DefaultProblemSpecificFunctions
{
  // Paper's thermicity refinement criterion: tag a cell when the difference
  // of thermicity to any neighbour exceeds thermicity_grad (paper: 0.1 1/us).
  AMREX_GPU_DEVICE
  AMREX_FORCE_INLINE
  static void set_problem_tags(
    const int i,
    const int j,
    const int k,
    amrex::Array4<amrex::EBCellFlag const> const& /*flags*/,
    amrex::Array4<char> const& tag,
    amrex::Array4<amrex::Real const> const& field,
    char tagval,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> /*dx*/,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> /*prob_lo*/,
    const amrex::Real /*time*/,
    const int level,
    ProbParmDevice const& pp) noexcept
  {
    if (level >= pp.max_thermicity_lev) {
      return;
    }
    const amrex::Real s0 = rde_thermicity(field, i, j, k);
    amrex::Real dmax = 0.0;
    for (int d = 0; d < AMREX_SPACEDIM; d++) {
      for (int sgn = -1; sgn <= 1; sgn += 2) {
        const int in = i + ((d == 0) ? sgn : 0);
        const int jn = j + ((d == 1) ? sgn : 0);
        if (field.contains(in, jn, k)) {
          dmax = amrex::max<amrex::Real>(
            dmax, std::abs(rde_thermicity(field, in, jn, k) - s0));
        }
      }
    }
    if (dmax >= pp.thermicity_grad) {
      tag(i, j, k) = tagval;
    }
  }
};

void pc_prob_close();

using ProblemSpecificFunctions = RDEProblemFunctions;

#endif
