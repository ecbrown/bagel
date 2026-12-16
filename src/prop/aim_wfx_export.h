//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: aim_wfx_export.h
// Copyright (C) 2026 Quantum Simulation Technologies, Inc.
//
// This file is part of the BAGEL package.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//

#ifndef __SRC_PROP_AIM_WFX_EXPORT_H
#define __SRC_PROP_AIM_WFX_EXPORT_H

#include <array>
#include <complex>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include <src/util/input/input.h>
#include <src/wfn/geometry.h>
#include <src/wfn/reference.h>

namespace bagel {
namespace aim_export {

struct UnrolledPrimitives {
  int n_prim = 0;
  std::vector<int> center;       // 1-based atom index
  std::vector<int> wfx_type;     // Keith 1..84 or extended >= 85
  std::vector<double> exponent;  // alpha > 0
  std::vector<int> lx;
  std::vector<int> ly;
  std::vector<int> lz;
};

struct BasisShellArchive {
  int n_records = 0;
  int n_primitives = 0;
  // Per-record fields, stored in the AIM Basis Shell Archive order.
  std::vector<int> records;       // [n_records][center,l,cart,group,norm,nprim]
  std::vector<int> primitive_offsets;
  std::vector<double> exponents;
  std::vector<double> contraction_coefficients;
};

struct SpinorBlockRDM1 {
  int state_index = 1;           // 1-based
  std::string kind;              // e.g. "CI_UNRELAXED"
  std::vector<double> re;        // row-major (n_sp * n_sp) or (n_mo * n_mo)
  std::vector<double> im;        // empty for 1c real
};

struct ActiveRDM2Block {
  int state_index = 1;           // 1-based
  std::string kind;              // e.g. "CI_UNRELAXED_GAMMA_APRQ"
  std::vector<double> re;        // row-major (n_act^4) chemist <a+_p a+_r a_s a_q>
  std::vector<double> im;        // empty for 1c real
};

struct StateMetaEntry {
  int state_index = 1;           // 1-based
  int mult = 1;
  int irrep = 1;
  double weight = 1.0;
  double energy = 0.0;
  std::string label;
  std::int64_t native_root = -1;
  int root_index_base = 1;
  bool has_native_root = false;
  bool root_resolved = false;
  std::int64_t ensemble_id = -1;
  bool has_ensemble_id = false;
  bool has_ensemble_member = false;
  bool ensemble_member = false;
  bool has_multiplicity = true;
  bool has_energy = true;
  bool has_ensemble_weight = true;
  bool solved = true;
  bool converged = true;
  bool selected = false;
  std::string symmetry;
  std::string spin_sector;
  std::string ensemble_label;
  std::string data_status;
};

struct ExtractedWavefunction {
  std::string title;
  std::string model;
  bool is_relativistic = false;  // 4c RelReference
  bool is_unrestricted = false;  // 1c UHF/ROHF with coeffA & coeffB
  bool has_multiref = false;
  bool has_london = false;

  int n_atoms = 0;
  std::vector<std::string> atom_names;
  std::vector<int> atomic_numbers;
  std::vector<double> nuclear_charges;
  std::vector<double> atom_xyz;  // 3 * n_atoms in Bohr

  double net_charge = 0.0;
  int n_elec = 0;
  int n_alpha = 0;
  int n_beta = 0;
  int multiplicity = 1;
  int target_state = 1;          // 1-based target state for primary export
  double total_energy = 0.0;
  double virial_ratio = 2.0;

  // External EM / London metadata
  std::array<double, 3> efield{{0.0, 0.0, 0.0}};
  std::array<double, 3> bfield{{0.0, 0.0, 0.0}};
  std::array<double, 3> vec_pot{{0.0, 0.0, 0.0}};
  std::array<double, 3> gauge_origin{{0.0, 0.0, 0.0}};

  // 1c / Large-component unrolled Cartesian primitives
  UnrolledPrimitives prim_l;
  BasisShellArchive basis_shell_l;
  BasisShellArchive basis_shell_s;
  std::vector<double> nuclear_gaussian_exponents;
  std::string nuclear_charge_model = "POINT";
  std::string relativistic_hamiltonian;

  // 1c MOs (row-major [n_mo_total][n_prim_l])
  int n_mo_occ = 0;
  int n_mo_total = 0;
  std::vector<double> mo_occ;
  std::vector<double> mo_ene;
  std::vector<std::string> mo_spin; // "Alpha and Beta", "Alpha", "Beta"
  std::vector<double> mo_coeff;     // n_mo_total * prim_l.n_prim

  // 4c Small-component unrolled Cartesian primitives & Kramers spinors
  UnrolledPrimitives prim_s;
  std::string kramers_mode = "KR";  // "KR" or "KU"
  int n_kp = 0;                     // electronic Kramers pairs
  int n_sp = 0;                     // 2 * n_kp
  std::vector<double> kp_eig;       // n_kp
  std::vector<double> kp_occ;       // n_kp
  std::vector<double> sp_eig;       // n_sp
  std::vector<double> sp_occ;       // n_sp
  // Spinor AO->prim arrays ordered [sp][prim][4 = {alpha_re, alpha_im, beta_re, beta_im}]
  std::vector<double> sp_large;     // n_sp * prim_l.n_prim * 4
  std::vector<double> sp_small;     // n_sp * prim_s.n_prim * 4

  // State-ensemble / GAS / active metadata
  int n_closed = 0;                 // 1c spatial or 4c Kramers pairs
  int n_act = 0;                    // 1c spatial or 4c Kramers pairs
  int n_act_elec = 0;
  std::vector<StateMetaEntry> states;

  // GAS table (n_gas rows of [gas_id, norb, min_e, max_e])
  int n_gas = 0;
  std::vector<int> gas_table;

  // 1c state-specific full 1-RDMs (over n_mo_total) and active 2-RDMs
  std::vector<SpinorBlockRDM1> rdm1_1c;
  std::vector<int> active_mo_1based;
  std::vector<ActiveRDM2Block> rdm2_1c;

  // 4c Kramers state-specific spinor 1-RDMs (over n_sp) and active spinor 2-RDMs (over 2*n_act)
  std::vector<SpinorBlockRDM1> krdm1;
  std::vector<int> active_spinor_1based;
  std::vector<ActiveRDM2Block> krdm2;
};

struct AimExportOptions {
  int state_index = 1;              // 1-based primary state
  bool quiet = false;
  std::string state_spin_sector;    // optional declared solver sector for this exported root
};

int lxyz_to_keith_type(int lx, int ly, int lz);

ExtractedWavefunction extract_wavefunction(
    const std::shared_ptr<const Geometry>& geom,
    const std::shared_ptr<const Reference>& ref,
    const AimExportOptions& opts = {});

bool write_wfx(
    const std::shared_ptr<const Geometry>& geom,
    const std::shared_ptr<const Reference>& ref,
    const std::string& path,
    const AimExportOptions& opts = {});

void export_wfx_task(
    const std::shared_ptr<const PTree>& itree,
    const std::shared_ptr<const Geometry>& geom,
    const std::shared_ptr<const Reference>& ref);

bool maybe_auto_export_wfx(
    const std::shared_ptr<const Geometry>& geom,
    const std::shared_ptr<const Reference>& ref,
    const std::string& input_stem);

} // namespace aim_export
} // namespace bagel

#endif
