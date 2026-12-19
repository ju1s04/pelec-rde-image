#ifndef PROB_PARM_H
#define PROB_PARM_H

// 2D unrolled rotating detonation engine (RDE), after
// Peng & Deiterding, Appl. Energy Combust. Sci. 21 (2025) 100316, Sec. 4.
// All values are CGS (cm, g, s, dyn/cm^2, erg).

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuMemory.H>

struct ProbParmDevice
{
  // Ambient / initial air (paper: 0.1 MPa, 300 K)
  amrex::Real p_amb = 1.0e6;
  amrex::Real T_amb = 300.0;

  // Injection: stagnation state of the premixed reactants (paper: 0.4 MPa,
  // 300 K) and discrete slots (paper: 2 mm wide, 2 mm apart -> 70 slots)
  amrex::Real p0_inj = 4.0e6;
  amrex::Real T0_inj = 300.0;
  amrex::Real slot_width = 0.2;
  amrex::Real slot_period = 0.4;
  amrex::Real t_inj_start = 2.0e-6; // injectors closed before this time
  amrex::Real gamma_inj = 1.4;      // computed in amrex_probinit
  amrex::Real cp_inj = 0.0;         // computed in amrex_probinit

  // Initial fresh-mixture layer (paper: 10 mm high, full length)
  amrex::Real layer_height = 1.0;

  // Ignition: hot high-pressure patch + inert N2 patch to its right so the
  // detonation runs in -x only (paper: two 10 mm x 10 mm patches)
  amrex::Real ign_xlo = 26.0;
  amrex::Real ign_xhi = 27.0;
  amrex::Real n2_xlo = 27.0;
  amrex::Real n2_xhi = 28.0;
  amrex::Real patch_height = 1.0;
  amrex::Real p_ign = 3.0e7;
  amrex::Real T_ign = 3000.0;

  // Thermicity refinement (paper Criterion 2: 0.1 1/us = 1e5 1/s)
  amrex::Real thermicity_grad = 1.0e5;
  int max_thermicity_lev = 10;

  // Mass fractions (set in amrex_probinit)
  amrex::GpuArray<amrex::Real, NUM_SPECIES> Y_fresh = {{0.0}};
  amrex::GpuArray<amrex::Real, NUM_SPECIES> Y_air = {{0.0}};
  amrex::GpuArray<amrex::Real, NUM_SPECIES> Y_burnt = {{0.0}};
  amrex::GpuArray<amrex::Real, NUM_SPECIES> Y_n2 = {{0.0}};
};

struct ProbParmHost
{
  ProbParmHost() = default;
};

#endif
