//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: aim_wfx_export.cc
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

#include <src/prop/aim_wfx_export.h>
#include <src/molecule/carsph_shell.h>
#include <src/util/constants.h>
#include <src/util/parallel/mpi_interface.h>
#include <src/wfn/rdm.h>
#include <src/wfn/relreference.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace std;

namespace bagel {
namespace aim_export {

namespace {

struct AOUnrollMap {
  UnrolledPrimitives prim;
  // Dense matrix size (n_prim x n_ao): ao_to_prim[ip * n_ao + iao]
  int n_ao = 0;
  vector<double> ao_to_prim;
};

int lxyz_to_keith_local(const int lx, const int ly, const int lz) {
  if (lx < 0 || ly < 0 || lz < 0)
    throw runtime_error("AIM WFX: negative Cartesian angular momentum exponent");
  static const int tab35[35][3] = {
    {0,0,0},
    {1,0,0}, {0,1,0}, {0,0,1},
    {2,0,0}, {0,2,0}, {0,0,2}, {1,1,0}, {1,0,1}, {0,1,1},
    {3,0,0}, {0,3,0}, {0,0,3}, {2,1,0}, {2,0,1}, {0,2,1}, {1,2,0}, {1,0,2}, {0,1,2}, {1,1,1},
    {4,0,0}, {0,4,0}, {0,0,4}, {3,1,0}, {3,0,1}, {1,3,0}, {0,3,1}, {1,0,3}, {0,1,3},
    {2,2,0}, {2,0,2}, {0,2,2}, {2,1,1}, {1,2,1}, {1,1,2}
  };
  const int ltot = lx + ly + lz;
  if (ltot <= 4) {
    for (int t = 1; t <= 35; ++t) {
      if (tab35[t - 1][0] == lx && tab35[t - 1][1] == ly && tab35[t - 1][2] == lz)
        return t;
    }
  }
  if (ltot == 5)
    return 36 + (lx * (13 - lx)) / 2 + ly;
  if (ltot == 6)
    return 57 + (lx * (15 - lx)) / 2 + ly;
  return 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly;
}

vector<array<int, 3>> bagel_cartesian_exponents(const int l) {
  vector<array<int, 3>> out;
  out.reserve(static_cast<size_t>((l + 1) * (l + 2) / 2));
  for (int z = 0; z <= l; ++z) {
    for (int y = 0; y <= l - z; ++y) {
      const int x = l - y - z;
      out.push_back({{x, y, z}});
    }
  }
  return out;
}

AOUnrollMap unroll_large_basis(const shared_ptr<const Geometry>& geom) {
  AOUnrollMap map_out;
  map_out.n_ao = static_cast<int>(geom->nbasis());

  struct TempPrim {
    int center = 1;
    int lx = 0, ly = 0, lz = 0;
    int wfx_type = 1;
    double alpha = 0.0;
    vector<pair<int, double>> ao_weights;
  };

  vector<TempPrim> temp;
  int ao_offset = 0;
  int atom_idx = 0;
  for (const auto& atom : geom->atoms()) {
    ++atom_idx;
    for (const auto& sh : atom->shells()) {
      if (sh->dummy()) continue;
      const int l = sh->angular_number();
      const int ncart = (l + 1) * (l + 2) / 2;
      const int nsph = 2 * l + 1;
      const int n_ang = sh->spherical() ? nsph : ncart;
      const int n_contr = sh->num_contracted();
      const int n_p = sh->num_primitive();
      const auto lxyz_list = bagel_cartesian_exponents(l);

      shared_ptr<Matrix> csmat;
      if (sh->spherical())
        csmat = carsph_matrix(l);

      for (int ip = 0; ip < n_p; ++ip) {
        const double alpha = sh->exponents(ip);
        for (int icart = 0; icart < ncart; ++icart) {
          TempPrim tp;
          tp.center = atom_idx;
          tp.lx = lxyz_list[icart][0];
          tp.ly = lxyz_list[icart][1];
          tp.lz = lxyz_list[icart][2];
          tp.wfx_type = lxyz_to_keith_local(tp.lx, tp.ly, tp.lz);
          tp.alpha = alpha;

          for (int ic = 0; ic < n_contr; ++ic) {
            const double d_cp = sh->contractions(ic).at(ip);
            if (d_cp == 0.0) continue;
            if (sh->spherical()) {
              for (int isph = 0; isph < nsph; ++isph) {
                const double w = d_cp * csmat->element(icart, isph);
                if (w != 0.0)
                  tp.ao_weights.emplace_back(ao_offset + ic * n_ang + isph, w);
              }
            } else {
              tp.ao_weights.emplace_back(ao_offset + ic * n_ang + icart, d_cp);
            }
          }
          if (!tp.ao_weights.empty())
            temp.push_back(std::move(tp));
        }
      }
      ao_offset += sh->nbasis();
    }
  }

  map_out.prim.n_prim = static_cast<int>(temp.size());
  map_out.prim.center.resize(temp.size());
  map_out.prim.wfx_type.resize(temp.size());
  map_out.prim.exponent.resize(temp.size());
  map_out.prim.lx.resize(temp.size());
  map_out.prim.ly.resize(temp.size());
  map_out.prim.lz.resize(temp.size());
  map_out.ao_to_prim.assign(temp.size() * static_cast<size_t>(map_out.n_ao), 0.0);

  for (size_t ip = 0; ip < temp.size(); ++ip) {
    map_out.prim.center[ip] = temp[ip].center;
    map_out.prim.wfx_type[ip] = temp[ip].wfx_type;
    map_out.prim.exponent[ip] = temp[ip].alpha;
    map_out.prim.lx[ip] = temp[ip].lx;
    map_out.prim.ly[ip] = temp[ip].ly;
    map_out.prim.lz[ip] = temp[ip].lz;
    for (const auto& aw : temp[ip].ao_weights)
      map_out.ao_to_prim[ip * static_cast<size_t>(map_out.n_ao) + static_cast<size_t>(aw.first)] += aw.second;
  }

  return map_out;
}

BasisShellArchive archive_large_basis_shells(const shared_ptr<const Geometry>& geom) {
  BasisShellArchive archive;
  archive.primitive_offsets.push_back(0);

  int atom_idx = 0;
  int group_idx = 0;
  for (const auto& atom : geom->atoms()) {
    ++atom_idx;
    for (const auto& sh : atom->shells()) {
      if (sh->dummy()) continue;
      const int n_prim = sh->num_primitive();
      const int l = sh->angular_number();
      const int cart = sh->spherical() ? 0 : 1;
      const int group = group_idx++;
      for (int ic = 0; ic < sh->num_contracted(); ++ic) {
        const auto coeff = sh->contractions(ic);
        if (n_prim <= 0 || static_cast<int>(coeff.size()) != n_prim)
          throw runtime_error("AIM export: BAGEL shell has inconsistent primitive/contraction dimensions");

        archive.records.push_back(atom_idx);
        archive.records.push_back(l);
        archive.records.push_back(cart);
        archive.records.push_back(group);
        // BAGEL stores primitive normalization and contraction normalization in
        // the coefficients already; the AIM reconstruction must not apply it again.
        archive.records.push_back(0);
        archive.records.push_back(n_prim);
        archive.exponents.insert(archive.exponents.end(), sh->exponents().begin(), sh->exponents().end());
        archive.contraction_coefficients.insert(archive.contraction_coefficients.end(), coeff.begin(), coeff.end());
        archive.n_primitives += n_prim;
        archive.primitive_offsets.push_back(archive.n_primitives);
        ++archive.n_records;
      }
    }
  }

  return archive;
}

BasisShellArchive archive_small_rkb_shells(const shared_ptr<const Geometry>& geom) {
  BasisShellArchive archive;
  archive.primitive_offsets.push_back(0);

  using ShellKey = tuple<int, int, double>;
  struct ShellKeyCmp {
    bool operator()(const ShellKey& a, const ShellKey& b) const {
      if (get<0>(a) != get<0>(b)) return get<0>(a) < get<0>(b);
      if (get<1>(a) != get<1>(b)) return get<1>(a) < get<1>(b);
      return get<2>(a) < get<2>(b);
    }
  };
  map<ShellKey, int, ShellKeyCmp> seen;

  int atom_idx = 0;
  for (const auto& atom : geom->atoms()) {
    ++atom_idx;
    for (const auto& sh : atom->shells()) {
      if (sh->dummy()) continue;
      const int l = sh->angular_number();
      for (const int small_l : {l - 1, l + 1}) {
        if (small_l < 0) continue;
        for (const double alpha : sh->exponents()) {
          const ShellKey key(atom_idx, small_l, alpha);
          if (seen.find(key) != seen.end()) continue;
          const int group = archive.n_records;
          seen.emplace(key, group);
          archive.records.push_back(atom_idx);
          archive.records.push_back(small_l);
          archive.records.push_back(1);  // RKB small basis is Cartesian and uncontracted.
          archive.records.push_back(group);
          archive.records.push_back(0);  // Coefficients already use unnormalized primitives.
          archive.records.push_back(1);
          archive.primitive_offsets.push_back(archive.n_primitives + 1);
          archive.exponents.push_back(alpha);
          archive.contraction_coefficients.push_back(1.0);
          ++archive.n_records;
          ++archive.n_primitives;
        }
      }
    }
  }

  return archive;
}

// Build deduplicated RKB small-component Cartesian primitives and derivative weights
// dg/dx_dir = sum_{kp} deriv_to_prim[dir][kp * n_prim_l + ip] * g_kp(r)
struct SmallUnrollMap {
  UnrolledPrimitives prim;
  int n_ao = 0;
  // 3 derivative blocks (0=d/dx, 1=d/dy, 2=d/dz), each (n_prim_s x n_ao)
  array<vector<double>, 3> d_ao_to_prim;
};

SmallUnrollMap unroll_small_rkb(const AOUnrollMap& large_map) {
  SmallUnrollMap sm;
  sm.n_ao = large_map.n_ao;

  // Deduplicate by (center, lx, ly, lz, exponent) preserving insertion order
  using Key = tuple<int, int, int, int, double>;
  struct KeyCmp {
    bool operator()(const Key& a, const Key& b) const {
      if (get<0>(a) != get<0>(b)) return get<0>(a) < get<0>(b);
      if (get<1>(a) != get<1>(b)) return get<1>(a) < get<1>(b);
      if (get<2>(a) != get<2>(b)) return get<2>(a) < get<2>(b);
      if (get<3>(a) != get<3>(b)) return get<3>(a) < get<3>(b);
      return get<4>(a) < get<4>(b) - 1.0e-13 * (1.0 + fabs(get<4>(a)));
    }
  };

  map<Key, int, KeyCmp> key_to_idx;
  auto get_or_add = [&](int ctr, int lx, int ly, int lz, double alpha) -> int {
    Key k(ctr, lx, ly, lz, alpha);
    auto it = key_to_idx.find(k);
    if (it != key_to_idx.end())
      return it->second;
    const int idx = sm.prim.n_prim++;
    key_to_idx.emplace(k, idx);
    sm.prim.center.push_back(ctr);
    sm.prim.lx.push_back(lx);
    sm.prim.ly.push_back(ly);
    sm.prim.lz.push_back(lz);
    sm.prim.wfx_type.push_back(lxyz_to_keith_local(lx, ly, lz));
    sm.prim.exponent.push_back(alpha);
    return idx;
  };

  struct Contrib {
    int sp_idx = 0;
    int dir = 0;
    int lp_idx = 0;
    double factor = 0.0;
  };
  vector<Contrib> contribs;
  contribs.reserve(static_cast<size_t>(large_map.prim.n_prim) * 6);

  for (int ip = 0; ip < large_map.prim.n_prim; ++ip) {
    const int ctr = large_map.prim.center[ip];
    const int lx = large_map.prim.lx[ip];
    const int ly = large_map.prim.ly[ip];
    const int lz = large_map.prim.lz[ip];
    const double alpha = large_map.prim.exponent[ip];
    const int l_arr[3] = {lx, ly, lz};

    for (int dir = 0; dir < 3; ++dir) {
      if (l_arr[dir] > 0) {
        int m_arr[3] = {lx, ly, lz};
        --m_arr[dir];
        const int sp_idx = get_or_add(ctr, m_arr[0], m_arr[1], m_arr[2], alpha);
        contribs.push_back({sp_idx, dir, ip, static_cast<double>(l_arr[dir])});
      }
      {
        int p_arr[3] = {lx, ly, lz};
        ++p_arr[dir];
        const int sp_idx = get_or_add(ctr, p_arr[0], p_arr[1], p_arr[2], alpha);
        contribs.push_back({sp_idx, dir, ip, -2.0 * alpha});
      }
    }
  }

  for (int dir = 0; dir < 3; ++dir)
    sm.d_ao_to_prim[dir].assign(static_cast<size_t>(sm.prim.n_prim) * static_cast<size_t>(sm.n_ao), 0.0);

  for (const auto& cb : contribs) {
    const double* ao_row = large_map.ao_to_prim.data() + static_cast<size_t>(cb.lp_idx) * static_cast<size_t>(sm.n_ao);
    double* dst_row = sm.d_ao_to_prim[cb.dir].data() + static_cast<size_t>(cb.sp_idx) * static_cast<size_t>(sm.n_ao);
    for (int iao = 0; iao < sm.n_ao; ++iao) {
      if (ao_row[iao] != 0.0)
        dst_row[iao] += cb.factor * ao_row[iao];
    }
  }

  return sm;
}

string sanitize_atom_name(const string& sym, const int index_1based) {
  string base;
  for (char ch : sym) {
    if (isalnum(static_cast<unsigned char>(ch)))
      base.push_back(static_cast<char>(toupper(static_cast<unsigned char>(ch))));
  }
  if (base.empty()) base = "X";
  return base + to_string(index_1based);
}

void write_ints(ostream& os, const vector<int>& vals, const int per_line = 5) {
  for (size_t i = 0; i < vals.size(); ++i) {
    os << " " << vals[i];
    if ((i + 1) % static_cast<size_t>(per_line) == 0 || i + 1 == vals.size())
      os << '\n';
  }
}

void write_reals(ostream& os, const vector<double>& vals, const int per_line = 5) {
  os << scientific << setprecision(15);
  for (size_t i = 0; i < vals.size(); ++i) {
    os << " " << setw(23) << vals[i];
    if ((i + 1) % static_cast<size_t>(per_line) == 0 || i + 1 == vals.size())
      os << '\n';
  }
}

void write_basis_shell_archive(ostream& os, const string& prefix, const BasisShellArchive& archive) {
  if (archive.n_records == 0) return;
  const string tag = prefix + " ";
  os << "<" << tag << "Record Count>\n " << archive.n_records << "\n</" << tag << "Record Count>\n";
  os << "<" << tag << "Records>\n";
  write_ints(os, archive.records, 6);
  os << "</" << tag << "Records>\n";
  os << "<" << tag << "Primitive Offsets>\n";
  write_ints(os, archive.primitive_offsets, 8);
  os << "</" << tag << "Primitive Offsets>\n";
  os << "<" << tag << "Primitive Exponents>\n";
  write_reals(os, archive.exponents);
  os << "</" << tag << "Primitive Exponents>\n";
  os << "<" << tag << "Contraction Coefficients>\n";
  write_reals(os, archive.contraction_coefficients);
  os << "</" << tag << "Contraction Coefficients>\n";
}

bool has_lx_gt4(const UnrolledPrimitives& p) {
  for (int i = 0; i < p.n_prim; ++i)
    if (p.lx[i] + p.ly[i] + p.lz[i] >= 5) return true;
  return false;
}

} // namespace

int lxyz_to_keith_type(int lx, int ly, int lz) {
  return lxyz_to_keith_local(lx, ly, lz);
}

ExtractedWavefunction extract_wavefunction(
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref,
    const AimExportOptions& opts) {

  if (!geom || !ref)
    throw runtime_error("AIM export requires non-null Geometry and Reference");

  ExtractedWavefunction out;
  out.n_atoms = static_cast<int>(geom->natom());
  out.atom_names.reserve(out.n_atoms);
  out.atomic_numbers.reserve(out.n_atoms);
  out.nuclear_charges.reserve(out.n_atoms);
  out.atom_xyz.reserve(static_cast<size_t>(out.n_atoms) * 3);

  double total_nuclear_charge = 0.0;
  int ia = 0;
  for (const auto& atom : geom->atoms()) {
    ++ia;
    out.atom_names.push_back(sanitize_atom_name(atom->name(), ia));
    out.atomic_numbers.push_back(atom->atom_number());
    out.nuclear_charges.push_back(atom->atom_charge());
    total_nuclear_charge += atom->atom_charge();
    const auto& pos = atom->position();
    out.atom_xyz.push_back(pos[0]);
    out.atom_xyz.push_back(pos[1]);
    out.atom_xyz.push_back(pos[2]);
    out.nuclear_gaussian_exponents.push_back(atom->atom_exponent());
    if (atom->atom_exponent() > 0.0)
      out.nuclear_charge_model = "GAUSSIAN";
  }

  for (int k = 0; k < 3; ++k) {
    out.efield[k] = geom->external(k);
    out.bfield[k] = geom->magnetic_field(k);
  }
  out.has_london = geom->london();

  out.n_elec = static_cast<int>(geom->nele());
  out.net_charge = total_nuclear_charge - static_cast<double>(out.n_elec);

  const AOUnrollMap large_map = unroll_large_basis(geom);
  out.prim_l = large_map.prim;
  out.basis_shell_l = archive_large_basis_shells(geom);

  const auto relref = dynamic_pointer_cast<const RelReference>(ref);
  if (relref) {
    out.is_relativistic = true;
    const auto scoeff = relref->relcoeff();
    if (!scoeff)
      throw runtime_error("AIM export: RelReference has null relcoeff()");

    const int nbas = large_map.n_ao;
    assert(scoeff->ndim() == 4 * nbas);
    out.n_sp = static_cast<int>(scoeff->mdim());
    out.n_kp = out.n_sp / 2;
    out.n_closed = relref->nclosed();
    out.n_act = relref->nact();
    out.has_multiref = (relref->nact() > 0 && relref->ciwfn() != nullptr);
    out.kramers_mode = (relref->kramers() && !geom->nonzero_magnetic_field()) ? "KR" : "KU";
    out.relativistic_hamiltonian = relref->breit() ? "4C_DCB" : (relref->gaunt() ? "4C_DCG" : "4C_DC");

    const SmallUnrollMap small_map = unroll_small_rkb(large_map);
    out.prim_s = small_map.prim;
    out.basis_shell_s = archive_small_rkb_shells(geom);

    // Spinor eigenvalues and ground-level occupations
    out.kp_eig.assign(out.n_kp, 0.0);
    out.kp_occ.assign(out.n_kp, 0.0);
    out.sp_eig.assign(out.n_sp, 0.0);
    out.sp_occ.assign(out.n_sp, 0.0);
    for (int p = 0; p < out.n_kp; ++p) {
      const double ea = (p < static_cast<int>(relref->eig().size())) ? relref->eig()(p) : 0.0;
      const double eb = (p < static_cast<int>(relref->eigB().size())) ? relref->eigB()(p) : ea;
      out.kp_eig[p] = 0.5 * (ea + eb);
      out.sp_eig[2 * p] = ea;
      out.sp_eig[2 * p + 1] = eb;

      double oa = (p < static_cast<int>(relref->occup().size())) ? relref->occup()(p) : 0.0;
      double ob = (p < static_cast<int>(relref->occupB().size())) ? relref->occupB()(p) : oa;
      if (p < out.n_closed && oa == 0.0 && ob == 0.0) {
        oa = 1.0;
        ob = 1.0;
      }
      out.sp_occ[2 * p] = oa;
      out.sp_occ[2 * p + 1] = ob;
      out.kp_occ[p] = oa + ob;
    }

    // Check electron count if non-neutral charge
    int n_occ_elec = out.n_closed * 2;
    if (out.has_multiref && relref->rdm1_av()) {
      double act_tr = 0.0;
      const auto r1av = relref->rdm1_av();
      for (int u = 0; u < 2 * out.n_act; ++u)
        act_tr += r1av->element(u, u).real();
      out.n_act_elec = static_cast<int>(llround(act_tr));
      n_occ_elec += out.n_act_elec;
      out.n_elec = n_occ_elec;
      out.net_charge = total_nuclear_charge - static_cast<double>(out.n_elec);
    } else if (out.n_act > 0 && !out.has_multiref) {
      // Open-shell DHF (e.g., 1 odd electron)
      out.n_act_elec = 1;
      if (out.n_closed * 2 < out.n_sp) {
        out.sp_occ[out.n_closed * 2] = 1.0;
        out.kp_occ[out.n_closed] = 1.0;
      }
      n_occ_elec = out.n_closed * 2 + 1;
      out.n_elec = n_occ_elec;
      out.net_charge = total_nuclear_charge - static_cast<double>(out.n_elec);
    }
    out.n_alpha = (out.n_elec + 1) / 2;
    out.n_beta = out.n_elec / 2;
    // A four-component spinor state has no alpha/beta population rule that
    // determines total spin multiplicity, especially with Gaunt or Breit terms.
    out.multiplicity = 0;

    // Large and Small spinor coefficients mapped from AO to unrolled Cartesian primitives
    const int npl = out.prim_l.n_prim;
    const int nps = out.prim_s.n_prim;
    out.sp_large.assign(static_cast<size_t>(out.n_sp) * static_cast<size_t>(npl) * 4, 0.0);
    out.sp_small.assign(static_cast<size_t>(out.n_sp) * static_cast<size_t>(nps) * 4, 0.0);

    const double inv_2c = 1.0 / (2.0 * c__);
    for (int isp = 0; isp < out.n_sp; ++isp) {
      const complex<double>* col = scoeff->element_ptr(0, isp);
      double* dl = out.sp_large.data() + static_cast<size_t>(isp) * static_cast<size_t>(npl) * 4;
      for (int ip = 0; ip < npl; ++ip) {
        const double* w = large_map.ao_to_prim.data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        complex<double> a_val(0.0, 0.0), b_val(0.0, 0.0);
        for (int iao = 0; iao < nbas; ++iao) {
          if (w[iao] == 0.0) continue;
          a_val += w[iao] * col[iao];
          b_val += w[iao] * col[nbas + iao];
        }
        dl[4 * ip + 0] = a_val.real();
        dl[4 * ip + 1] = a_val.imag();
        dl[4 * ip + 2] = b_val.real();
        dl[4 * ip + 3] = b_val.imag();
      }

      // Small-component spinor:
      // chi^S_alpha = (-i/(2c)) [ d_z c^{S+} + (d_x - i d_y) c^{S-} ]
      //             = (-i/(2c)) d_z c^{S+} + (-i/(2c)) d_x c^{S-} + (-1/(2c)) d_y c^{S-}
      // chi^S_beta  = (-i/(2c)) [ (d_x + i d_y) c^{S+} - d_z c^{S-} ]
      //             = (-i/(2c)) d_x c^{S+} + (+1/(2c)) d_y c^{S+} + (+i/(2c)) d_z c^{S-}
      double* ds = out.sp_small.data() + static_cast<size_t>(isp) * static_cast<size_t>(nps) * 4;
      for (int ip = 0; ip < nps; ++ip) {
        const double* wx = small_map.d_ao_to_prim[0].data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        const double* wy = small_map.d_ao_to_prim[1].data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        const double* wz = small_map.d_ao_to_prim[2].data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        complex<double> sp_dx(0.0), sp_dy(0.0), sp_dz(0.0);
        complex<double> sm_dx(0.0), sm_dy(0.0), sm_dz(0.0);
        for (int iao = 0; iao < nbas; ++iao) {
          const complex<double> csp = col[2 * nbas + iao];
          const complex<double> csm = col[3 * nbas + iao];
          sp_dx += wx[iao] * csp;  sp_dy += wy[iao] * csp;  sp_dz += wz[iao] * csp;
          sm_dx += wx[iao] * csm;  sm_dy += wy[iao] * csm;  sm_dz += wz[iao] * csm;
        }
        const complex<double> minus_i(0.0, -inv_2c);
        const complex<double> plus_i(0.0, inv_2c);
        const complex<double> sa = minus_i * sp_dz + minus_i * sm_dx - inv_2c * sm_dy;
        const complex<double> sb = minus_i * sp_dx + inv_2c * sp_dy + plus_i * sm_dz;
        ds[4 * ip + 0] = sa.real();
        ds[4 * ip + 1] = sa.imag();
        ds[4 * ip + 2] = sb.real();
        ds[4 * ip + 3] = sb.imag();
      }
    }

    // Populate scalar placeholder fields so AIM classic WFX header invariants are consistent
    out.n_mo_total = out.n_kp;
    out.n_mo_occ = min(out.n_kp, max(1, (out.n_elec + 1) / 2));
    out.mo_occ = out.kp_occ;
    out.mo_ene = out.kp_eig;
    out.mo_spin.assign(out.n_mo_total, "Alpha and Beta");
    out.mo_coeff.assign(static_cast<size_t>(out.n_mo_total) * static_cast<size_t>(npl), 0.0);
    for (int p = 0; p < out.n_kp; ++p) {
      const double* dl = out.sp_large.data() + static_cast<size_t>(2 * p) * static_cast<size_t>(npl) * 4;
      double* mc = out.mo_coeff.data() + static_cast<size_t>(p) * static_cast<size_t>(npl);
      for (int ip = 0; ip < npl; ++ip)
        mc[ip] = dl[4 * ip + 0];
    }

    // States, GAS, 4c KRDM1 & K2RDM2
    const auto& energies = relref->energy();
    if (energies.empty())
      throw runtime_error("AIM export: relativistic Reference has no native total energy");
    const int nst = static_cast<int>(energies.size());
    if (opts.state_index < 1 || opts.state_index > nst)
      throw runtime_error("AIM export: requested relativistic state is outside the native state list");
    out.target_state = opts.state_index;
    out.total_energy = energies.at(static_cast<size_t>(out.target_state - 1));
    const auto& sw = relref->state_weights();
    for (int ist = 0; ist < nst; ++ist) {
      StateMetaEntry sm;
      sm.state_index = ist + 1;
      sm.mult = 0;
      sm.irrep = 0;
      sm.weight = (ist < static_cast<int>(sw.size())) ? sw[ist] : (1.0 / static_cast<double>(nst));
      sm.energy = (ist < static_cast<int>(relref->energy().size())) ? relref->energy(ist) : out.total_energy;
      sm.label = out.has_multiref ? ("BAGEL_ZCASSCF_NATIVE_ROOT_" + to_string(ist + 1)) : "BAGEL_DHF_NATIVE_ROOT_1";
      sm.native_root = ist + 1;
      sm.root_index_base = 1;
      sm.has_native_root = true;
      // BAGEL supplies an ordered native root here but no spatial irrep label.
      // Keep the root and its source base; exact root-plus-symmetry resolution
      // remains unavailable rather than guessing an irrep.
      sm.root_resolved = false;
      sm.ensemble_id = 0;
      sm.has_ensemble_id = out.has_multiref;
      sm.has_ensemble_member = true;
      sm.ensemble_member = out.has_multiref;
      sm.has_multiplicity = false;
      sm.has_energy = true;
      sm.has_ensemble_weight = out.has_multiref;
      sm.solved = true;
      sm.converged = true;
      sm.selected = (ist + 1 == out.target_state);
      sm.spin_sector = opts.state_spin_sector;
      if (out.has_multiref) {
        sm.ensemble_label = "BAGEL_ZCASSCF_STATE_AVERAGE";
        sm.data_status = "legacy 4c state-specific Kramers 1-RDM and active 2-RDM blocks exported; spatial symmetry unavailable";
      } else {
        sm.data_status = "single-determinant 4c spinor state; pair density is determinant-derived; spatial symmetry unavailable";
      }
      out.states.push_back(std::move(sm));
    }

    if (relref->gas()) {
      const auto g = relref->gas();
      out.n_gas = g->ngas();
      for (int ig = 0; ig < g->ngas(); ++ig) {
        out.gas_table.push_back(ig + 1);
        out.gas_table.push_back(g->norb()[ig]);
        out.gas_table.push_back(g->min_e()[ig]);
        out.gas_table.push_back(g->max_e()[ig]);
      }
    }

    out.model = out.has_multiref ? (out.n_gas > 0 ? "Z-SA-GASSCF" : "ZCASSCF") : "DHF";
    if (relref->gaunt()) out.model += "+Gaunt";
    if (relref->breit()) out.model += "+Breit";
    out.title = "BAGEL " + out.model + " 4c PGA-WFX-2.0 Wavefunction";

    const size_t nsp2 = static_cast<size_t>(out.n_sp) * static_cast<size_t>(out.n_sp);
    if (!out.has_multiref) {
      SpinorBlockRDM1 b;
      b.state_index = 1;
      b.kind = "CI_UNRELAXED";
      b.re.assign(nsp2, 0.0);
      b.im.assign(nsp2, 0.0);
      for (int p = 0; p < out.n_sp; ++p)
        b.re[static_cast<size_t>(p) * out.n_sp + p] = out.sp_occ[p];
      out.krdm1.push_back(std::move(b));
    } else {
      const int na = out.n_act;
      const int na_sp = 2 * na;
      out.active_spinor_1based.resize(na_sp);
      for (int u = 0; u < na_sp; ++u)
        out.active_spinor_1based[u] = out.n_closed * 2 + u + 1;

      auto block_to_striped = [na](int blk_idx) -> int {
        return (blk_idx < na) ? (2 * blk_idx) : (2 * (blk_idx - na) + 1);
      };
      auto striped_to_block = [na](int stp_idx) -> int {
        return (stp_idx % 2 == 0) ? (stp_idx / 2) : (na + stp_idx / 2);
      };

      for (int ist = 0; ist < nst; ++ist) {
        SpinorBlockRDM1 b1;
        b1.state_index = ist + 1;
        b1.kind = "CI_UNRELAXED";
        b1.re.assign(nsp2, 0.0);
        b1.im.assign(nsp2, 0.0);
        for (int c = 0; c < out.n_closed * 2; ++c)
          b1.re[static_cast<size_t>(c) * out.n_sp + c] = 1.0;

        const auto kr1 = relref->rdm1(ist, ist);
        if (!kr1)
          throw runtime_error("AIM export: missing state-specific relativistic 1-RDM for native root " + to_string(ist + 1));
        const auto r1exp = expand_kramers<1, complex<double>>(kr1, static_cast<size_t>(na));
        for (int i = 0; i < na_sp; ++i) {
          const int si = out.n_closed * 2 + block_to_striped(i);
          for (int j = 0; j < na_sp; ++j) {
            const int sj = out.n_closed * 2 + block_to_striped(j);
            const complex<double> val = r1exp->element(i, j);
            b1.re[static_cast<size_t>(si) * out.n_sp + sj] = val.real();
            b1.im[static_cast<size_t>(si) * out.n_sp + sj] = val.imag();
          }
        }
        out.krdm1.push_back(std::move(b1));

        // Update primary spinor occupations from target_state 1-RDM
        if (ist + 1 == out.target_state) {
          const auto& ref_r1 = out.krdm1.back().re;
          for (int c = 0; c < out.n_sp; ++c)
            out.sp_occ[c] = ref_r1[static_cast<size_t>(c) * out.n_sp + c];
          for (int kp = 0; kp < out.n_kp; ++kp)
            out.kp_occ[kp] = out.sp_occ[2 * kp] + out.sp_occ[2 * kp + 1];
        }

        const auto kr2 = relref->rdm2(ist, ist);
        if (!kr2)
          throw runtime_error("AIM export: missing state-specific relativistic active 2-RDM for native root " + to_string(ist + 1));
        const auto r2exp = expand_kramers<2, complex<double>>(kr2, static_cast<size_t>(na));
        const size_t n4 = static_cast<size_t>(na_sp) * na_sp * na_sp * na_sp;
        ActiveRDM2Block b2;
        b2.state_index = ist + 1;
        b2.kind = "CI_UNRELAXED_GAMMA_APRQ";
        b2.re.resize(n4);
        b2.im.resize(n4);
        for (int p = 0; p < na_sp; ++p) {
          const int bp = striped_to_block(p);
          for (int q = 0; q < na_sp; ++q) {
            const int bq = striped_to_block(q);
            for (int r = 0; r < na_sp; ++r) {
              const int br = striped_to_block(r);
              for (int s = 0; s < na_sp; ++s) {
                const int bs = striped_to_block(s);
                const size_t idx = (((static_cast<size_t>(p) * na_sp + q) * na_sp + r) * na_sp + s);
                const complex<double> g = r2exp->element(bp, bq, br, bs);
                b2.re[idx] = g.real();
                b2.im[idx] = g.imag();
              }
            }
          }
        }
        out.krdm2.push_back(std::move(b2));
      }
    }

  } else if (ref->coeffB() != nullptr) {
    // 1c unrestricted UHF/ROHF with separate Alpha & Beta orbitals
    out.is_unrestricted = true;
    const auto ca = ref->coeffA() ? ref->coeffA() : ref->coeff();
    const auto cb = ref->coeffB();
    if (!ca || !cb)
      throw runtime_error("AIM export: unrestricted Reference missing MO coefficients");

    const int nbas = large_map.n_ao;
    const int na_occ = ref->noccA() > 0 ? ref->noccA() : ref->nclosed();
    const int nb_occ = ref->noccB() > 0 ? ref->noccB() : ref->nclosed();
    out.n_alpha = na_occ;
    out.n_beta = nb_occ;
    out.n_elec = na_occ + nb_occ;
    out.multiplicity = abs(na_occ - nb_occ) + 1;
    out.net_charge = total_nuclear_charge - static_cast<double>(out.n_elec);

    out.n_mo_occ = na_occ + nb_occ;
    out.n_mo_total = out.n_mo_occ;
    out.mo_occ.assign(out.n_mo_total, 1.0);
    out.mo_ene.assign(out.n_mo_total, 0.0);
    out.mo_spin.reserve(out.n_mo_total);
    for (int i = 0; i < na_occ; ++i) {
      out.mo_spin.push_back("Alpha");
      if (i < static_cast<int>(ref->eig().size()))
        out.mo_ene[i] = ref->eig()(i);
    }
    for (int i = 0; i < nb_occ; ++i) {
      out.mo_spin.push_back("Beta");
      if (i < static_cast<int>(ref->eigB().size()))
        out.mo_ene[na_occ + i] = ref->eigB()(i);
    }

    const int npl = out.prim_l.n_prim;
    out.mo_coeff.assign(static_cast<size_t>(out.n_mo_total) * static_cast<size_t>(npl), 0.0);
    for (int i = 0; i < na_occ; ++i) {
      const double* col = ca->element_ptr(0, i);
      double* dst = out.mo_coeff.data() + static_cast<size_t>(i) * static_cast<size_t>(npl);
      for (int ip = 0; ip < npl; ++ip) {
        const double* w = large_map.ao_to_prim.data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        double v = 0.0;
        for (int iao = 0; iao < nbas; ++iao)
          v += w[iao] * col[iao];
        dst[ip] = v;
      }
    }
    for (int i = 0; i < nb_occ; ++i) {
      const double* col = cb->element_ptr(0, i);
      double* dst = out.mo_coeff.data() + static_cast<size_t>(na_occ + i) * static_cast<size_t>(npl);
      for (int ip = 0; ip < npl; ++ip) {
        const double* w = large_map.ao_to_prim.data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        double v = 0.0;
        for (int iao = 0; iao < nbas; ++iao)
          v += w[iao] * col[iao];
        dst[ip] = v;
      }
    }

    out.total_energy = !ref->energy().empty() ? ref->energy(0) : 0.0;
    out.model = "UHF";
    out.title = "BAGEL UHF AIM-WFX-3.0 Wavefunction";
    out.states.push_back({1, out.multiplicity, 1, 1.0, out.total_energy, "BAGEL_UHF_GS"});

  } else {
    // 1c spin-restricted RHF / KS / CASSCF / SA-GASSCF / FCI
    const auto c = ref->coeff();
    if (!c)
      throw runtime_error("AIM export: Reference has null coeff()");

    const int nbas = large_map.n_ao;
    out.n_closed = ref->nclosed();
    out.n_act = ref->nact();
    out.n_mo_total = static_cast<int>(c->mdim());
    out.has_multiref = (out.n_act > 0 && ref->rdm1_av() != nullptr);

    const int npl = out.prim_l.n_prim;
    out.mo_coeff.assign(static_cast<size_t>(out.n_mo_total) * static_cast<size_t>(npl), 0.0);
    for (int imo = 0; imo < out.n_mo_total; ++imo) {
      const double* col = c->element_ptr(0, imo);
      double* dst = out.mo_coeff.data() + static_cast<size_t>(imo) * static_cast<size_t>(npl);
      for (int ip = 0; ip < npl; ++ip) {
        const double* w = large_map.ao_to_prim.data() + static_cast<size_t>(ip) * static_cast<size_t>(nbas);
        double v = 0.0;
        for (int iao = 0; iao < nbas; ++iao)
          v += w[iao] * col[iao];
        dst[ip] = v;
      }
    }

    out.mo_ene.assign(out.n_mo_total, 0.0);
    for (int imo = 0; imo < min(out.n_mo_total, static_cast<int>(ref->eig().size())); ++imo)
      out.mo_ene[imo] = ref->eig()(imo);

    out.mo_spin.assign(out.n_mo_total, "Alpha and Beta");
    out.mo_occ.assign(out.n_mo_total, 0.0);
    for (int i = 0; i < min(out.n_closed, out.n_mo_total); ++i)
      out.mo_occ[i] = 2.0;

    const int nst = max(1, static_cast<int>(ref->nstate()));
    out.target_state = (opts.state_index >= 1 && opts.state_index <= nst) ? opts.state_index : 1;
    out.total_energy = !ref->energy().empty() ? ref->energy(out.target_state - 1) : 0.0;

    if (out.has_multiref) {
      const auto r1av = ref->rdm1_av();
      double act_tr = 0.0;
      for (int u = 0; u < out.n_act; ++u) {
        const double occ_u = r1av->element(u, u);
        if (out.n_closed + u < out.n_mo_total)
          out.mo_occ[out.n_closed + u] = occ_u;
        act_tr += occ_u;
      }
      out.n_act_elec = static_cast<int>(llround(act_tr));
      out.n_elec = 2 * out.n_closed + out.n_act_elec;
      out.n_mo_occ = min(out.n_mo_total, out.n_closed + out.n_act);

      int n_spin_det = 0;
      if (ref->ciwfn() && ref->ciwfn()->det())
        n_spin_det = ref->ciwfn()->det()->nspin();
      out.multiplicity = n_spin_det + 1;
      out.n_alpha = (out.n_elec + n_spin_det) / 2;
      out.n_beta = (out.n_elec - n_spin_det) / 2;
      out.net_charge = total_nuclear_charge - static_cast<double>(out.n_elec);

      if (ref->gas()) {
        const auto g = ref->gas();
        out.n_gas = g->ngas();
        for (int ig = 0; ig < g->ngas(); ++ig) {
          out.gas_table.push_back(ig + 1);
          out.gas_table.push_back(g->norb()[ig]);
          out.gas_table.push_back(g->min_e()[ig]);
          out.gas_table.push_back(g->max_e()[ig]);
        }
      }

      const auto& sw = ref->state_weights();
      for (int ist = 0; ist < nst; ++ist) {
        StateMetaEntry sm;
        sm.state_index = ist + 1;
        sm.mult = out.multiplicity;
        sm.irrep = 1;
        sm.weight = (ist < static_cast<int>(sw.size())) ? sw[ist] : (1.0 / static_cast<double>(nst));
        sm.energy = (ist < static_cast<int>(ref->energy().size())) ? ref->energy(ist) : out.total_energy;
        sm.label = (out.n_gas > 0 ? "BAGEL_SAGASSCF_R" : "BAGEL_CASSCF_R") + to_string(ist + 1);
        out.states.push_back(std::move(sm));
      }

      out.model = (out.n_gas > 0) ? "SA-GASSCF" : "CASSCF";
      out.title = "BAGEL " + out.model + " AIM-WFX-3.0 Wavefunction";

      out.active_mo_1based.resize(out.n_act);
      for (int u = 0; u < out.n_act; ++u)
        out.active_mo_1based[u] = out.n_closed + u + 1;

      const size_t nmo2 = static_cast<size_t>(out.n_mo_total) * static_cast<size_t>(out.n_mo_total);
      for (int ist = 0; ist < nst; ++ist) {
        SpinorBlockRDM1 b1;
        b1.state_index = ist + 1;
        b1.kind = "CI_UNRELAXED";
        b1.re.assign(nmo2, 0.0);
        for (int c_i = 0; c_i < out.n_closed; ++c_i)
          b1.re[static_cast<size_t>(c_i) * out.n_mo_total + c_i] = 2.0;

        shared_ptr<const RDM<1>> r1st = (ref->rdm1() && ist < static_cast<int>(ref->rdm1()->size()))
                                        ? ref->rdm1(ist) : ref->rdm1_av();
        for (int u = 0; u < out.n_act; ++u) {
          for (int v = 0; v < out.n_act; ++v) {
            const double val = 0.5 * (r1st->element(u, v) + r1st->element(v, u));
            b1.re[static_cast<size_t>(out.n_closed + u) * out.n_mo_total + (out.n_closed + v)] = val;
          }
        }
        if (ist + 1 == out.target_state) {
          for (int u = 0; u < out.n_act; ++u)
            out.mo_occ[out.n_closed + u] = b1.re[static_cast<size_t>(out.n_closed + u) * out.n_mo_total + (out.n_closed + u)];
        }
        out.rdm1_1c.push_back(std::move(b1));

        shared_ptr<const RDM<2>> r2st = (ref->rdm2() && ist < static_cast<int>(ref->rdm2()->size()))
                                        ? ref->rdm2()->at(ist) : ref->rdm2_av();
        if (r2st) {
          const size_t na = static_cast<size_t>(out.n_act);
          ActiveRDM2Block b2;
          b2.state_index = ist + 1;
          b2.kind = "CI_UNRELAXED";
          b2.re.resize(na * na * na * na);
          for (int p = 0; p < out.n_act; ++p)
            for (int q = 0; q < out.n_act; ++q)
              for (int r = 0; r < out.n_act; ++r)
                for (int s = 0; s < out.n_act; ++s) {
                  const size_t idx = (((static_cast<size_t>(p) * na + q) * na + r) * na + s);
                  b2.re[idx] = r2st->element(p, q, r, s);
                }
          out.rdm2_1c.push_back(std::move(b2));
        }
      }
    } else {
      // Closed-shell / single-reference RHF / MP2
      const int nclosed = min(out.n_closed, out.n_mo_total);
      out.n_mo_occ = nclosed;
      out.n_elec = 2 * nclosed;
      out.n_alpha = nclosed;
      out.n_beta = nclosed;
      out.multiplicity = 1;
      out.net_charge = total_nuclear_charge - static_cast<double>(out.n_elec);
      out.model = "RHF";
      out.title = "BAGEL RHF AIM-WFX-3.0 Wavefunction";
      out.states.push_back({1, 1, 1, 1.0, out.total_energy, "BAGEL_RHF_GS"});
    }
  }

  return out;
}

bool write_wfx(
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref,
    const string& path,
    const AimExportOptions& opts) {

  if (mpi__->rank() != 0)
    return true;

  const ExtractedWavefunction w = extract_wavefunction(geom, ref, opts);

  const filesystem::path fpath(path);
  if (fpath.has_parent_path())
    filesystem::create_directories(fpath.parent_path());

  ofstream os(path);
  if (!os)
    throw runtime_error("AIM WFX: failed to open output file " + path);

  os << "<Title>\n " << w.title << "\n</Title>\n";
  os << "<Keywords>\n GTO\n</Keywords>\n";
  os << "<Number of Nuclei>\n " << w.n_atoms << "\n</Number of Nuclei>\n";
  os << "<Number of Primitives>\n " << w.prim_l.n_prim << "\n</Number of Primitives>\n";
  os << "<Number of Occupied Molecular Orbitals>\n " << w.n_mo_occ << "\n</Number of Occupied Molecular Orbitals>\n";
  os << "<Number of Perturbations>\n 0\n</Number of Perturbations>\n";
  os << scientific << setprecision(15);
  os << "<Net Charge>\n " << setw(23) << w.net_charge << "\n</Net Charge>\n";
  os << "<Number of Electrons>\n " << w.n_elec << "\n</Number of Electrons>\n";
  os << "<Number of Alpha Electrons>\n " << w.n_alpha << "\n</Number of Alpha Electrons>\n";
  os << "<Number of Beta Electrons>\n " << w.n_beta << "\n</Number of Beta Electrons>\n";
  if (w.multiplicity > 0)
    os << "<Electronic Spin Multiplicity>\n " << w.multiplicity << "\n</Electronic Spin Multiplicity>\n";
  os << "<Model>\n " << w.model << "\n</Model>\n";

  os << "<Nuclear Names>\n";
  for (const auto& nm : w.atom_names)
    os << " " << nm << '\n';
  os << "</Nuclear Names>\n";

  os << "<Atomic Numbers>\n";
  for (int z : w.atomic_numbers)
    os << " " << z << '\n';
  os << "</Atomic Numbers>\n";

  os << "<Nuclear Charges>\n";
  for (double q : w.nuclear_charges)
    os << " " << setw(23) << q << '\n';
  os << "</Nuclear Charges>\n";

  os << "<Nuclear Cartesian Coordinates>\n";
  for (int i = 0; i < w.n_atoms; ++i)
    os << " " << setw(23) << w.atom_xyz[3 * i + 0]
       << " " << setw(23) << w.atom_xyz[3 * i + 1]
       << " " << setw(23) << w.atom_xyz[3 * i + 2] << '\n';
  os << "</Nuclear Cartesian Coordinates>\n";

  os << "<Primitive Centers>\n";
  write_ints(os, w.prim_l.center);
  os << "</Primitive Centers>\n";

  os << "<Primitive Types>\n";
  write_ints(os, w.prim_l.wfx_type);
  os << "</Primitive Types>\n";

  os << "<Primitive Exponents>\n";
  write_reals(os, w.prim_l.exponent);
  os << "</Primitive Exponents>\n";

  os << "<Molecular Orbital Occupation Numbers>\n";
  write_reals(os, vector<double>(w.mo_occ.begin(), w.mo_occ.begin() + w.n_mo_occ));
  os << "</Molecular Orbital Occupation Numbers>\n";

  os << "<Molecular Orbital Energies>\n";
  write_reals(os, vector<double>(w.mo_ene.begin(), w.mo_ene.begin() + w.n_mo_occ));
  os << "</Molecular Orbital Energies>\n";

  os << "<Molecular Orbital Spin Types>\n";
  for (int i = 0; i < w.n_mo_occ; ++i)
    os << " " << w.mo_spin[i] << '\n';
  os << "</Molecular Orbital Spin Types>\n";

  os << "<Molecular Orbital Primitive Coefficients>\n";
  for (int i = 0; i < w.n_mo_occ; ++i) {
    os << "<MO Number>\n " << (i + 1) << "\n</MO Number>\n";
    const double* p = w.mo_coeff.data() + static_cast<size_t>(i) * static_cast<size_t>(w.prim_l.n_prim);
    write_reals(os, vector<double>(p, p + w.prim_l.n_prim));
  }
  os << "</Molecular Orbital Primitive Coefficients>\n";

  os << scientific << setprecision(15);
  os << "<Energy = T + Vne + Vee + Vnn>\n " << setw(23) << w.total_energy << "\n</Energy = T + Vne + Vee + Vnn>\n";
  os << "<Virial Ratio (-V/T)>\n " << setw(23) << w.virial_ratio << "\n</Virial Ratio (-V/T)>\n";

  // Extended AIM-WFX-3.0 / PGA-WFX-2.0 metadata
  os << "<AIM Extended WFX Version>\n AIM-WFX-3.0  BAGEL\n</AIM Extended WFX Version>\n";
  os << "<PGA Extended WFX Version>\n PGA-WFX-2.0  BAGEL\n</PGA Extended WFX Version>\n";

  if (has_lx_gt4(w.prim_l)) {
    os << "<Primitive Exponents Lx Ly Lz>\n";
    for (int i = 0; i < w.prim_l.n_prim; ++i)
      os << " " << setw(6) << w.prim_l.lx[i] << " " << setw(6) << w.prim_l.ly[i] << " " << setw(6) << w.prim_l.lz[i] << '\n';
    os << "</Primitive Exponents Lx Ly Lz>\n";
  }

  write_basis_shell_archive(os, w.is_relativistic ? "AIM Large Basis Shell" : "AIM Basis Shell", w.basis_shell_l);
  if (w.is_relativistic)
    write_basis_shell_archive(os, "AIM Small Basis Shell", w.basis_shell_s);

  os << "<Extended MO Count>\n " << w.n_mo_total << "\n</Extended MO Count>\n";
  os << "<Extended MO Primitive Coefficients>\n";
  for (int i = 0; i < w.n_mo_total; ++i) {
    os << "<MO Number>\n " << (i + 1) << "\n</MO Number>\n";
    const double* p = w.mo_coeff.data() + static_cast<size_t>(i) * static_cast<size_t>(w.prim_l.n_prim);
    write_reals(os, vector<double>(p, p + w.prim_l.n_prim));
  }
  os << "</Extended MO Primitive Coefficients>\n";

  // External EM / London fields
  const bool any_em = (w.efield[0] != 0.0 || w.efield[1] != 0.0 || w.efield[2] != 0.0 ||
                       w.bfield[0] != 0.0 || w.bfield[1] != 0.0 || w.bfield[2] != 0.0 ||
                       w.has_london);
  if (any_em || w.is_relativistic) {
    os << scientific << setprecision(15);
    os << "<External Electromagnetic Fields>\n";
    os << " " << setw(23) << w.efield[0] << " " << setw(23) << w.efield[1] << " " << setw(23) << w.efield[2] << '\n';
    os << " " << setw(23) << w.bfield[0] << " " << setw(23) << w.bfield[1] << " " << setw(23) << w.bfield[2] << '\n';
    os << " " << setw(23) << w.vec_pot[0] << " " << setw(23) << w.vec_pot[1] << " " << setw(23) << w.vec_pot[2]
       << " " << setw(23) << w.gauge_origin[0] << " " << setw(23) << w.gauge_origin[1] << " " << setw(23) << w.gauge_origin[2] << '\n';
    os << "</External Electromagnetic Fields>\n";
    if (w.has_london)
      os << "<London GIAO Flag>\n 1\n</London GIAO Flag>\n";
  }

  // State ensemble metadata
  if (!w.states.empty()) {
    os << "<State Ensemble Metadata>\n " << w.states.size() << '\n';
    os << scientific << setprecision(15);
    for (const auto& sm : w.states)
      os << " " << sm.state_index << " " << sm.mult << " " << sm.irrep
         << " " << setw(23) << sm.weight << " " << setw(23) << sm.energy << " " << sm.label << '\n';
    os << "</State Ensemble Metadata>\n";
  }

  if (w.is_relativistic && !w.states.empty()) {
    os << "<AIM RDM State Catalog>\n";
    os << scientific << setprecision(15);
    for (const auto& sm : w.states) {
      os << "<AIM State Identity Record>\n";
      os << "<AIM State ID>\n " << (sm.state_index - 1) << "\n</AIM State ID>\n";
      os << "<AIM State Solved>\n " << (sm.solved ? 1 : 0) << "\n</AIM State Solved>\n";
      os << "<AIM State Converged>\n " << (sm.converged ? 1 : 0) << "\n</AIM State Converged>\n";
      os << "<AIM State Selected>\n " << (sm.selected ? 1 : 0) << "\n</AIM State Selected>\n";
      os << "<AIM Has Native Root>\n " << (sm.has_native_root ? 1 : 0) << "\n</AIM Has Native Root>\n";
      if (sm.has_native_root) {
        os << "<AIM Native Root>\n " << sm.native_root << "\n</AIM Native Root>\n";
        os << "<AIM Native Root Index Base>\n " << sm.root_index_base << "\n</AIM Native Root Index Base>\n";
        os << "<AIM Native Root Resolved>\n " << (sm.root_resolved ? 1 : 0) << "\n</AIM Native Root Resolved>\n";
      }
      os << "<AIM Has State Multiplicity>\n " << (sm.has_multiplicity ? 1 : 0) << "\n</AIM Has State Multiplicity>\n";
      if (sm.has_multiplicity)
        os << "<AIM State Multiplicity>\n " << sm.mult << "\n</AIM State Multiplicity>\n";
      os << "<AIM Has State Spin Projection>\n 0\n</AIM Has State Spin Projection>\n";
      os << "<AIM Has State Energy>\n " << (sm.has_energy ? 1 : 0) << "\n</AIM Has State Energy>\n";
      if (sm.has_energy)
        os << "<AIM State Energy Hartree>\n " << setw(23) << sm.energy << "\n</AIM State Energy Hartree>\n";
      os << "<AIM Has Ensemble ID>\n " << (sm.has_ensemble_id ? 1 : 0) << "\n</AIM Has Ensemble ID>\n";
      if (sm.has_ensemble_id)
        os << "<AIM Ensemble ID>\n " << sm.ensemble_id << "\n</AIM Ensemble ID>\n";
      os << "<AIM Has Ensemble Member>\n " << (sm.has_ensemble_member ? 1 : 0) << "\n</AIM Has Ensemble Member>\n";
      if (sm.has_ensemble_member)
        os << "<AIM Ensemble Member>\n " << (sm.ensemble_member ? 1 : 0) << "\n</AIM Ensemble Member>\n";
      os << "<AIM Has Ensemble Weight>\n " << (sm.has_ensemble_weight ? 1 : 0) << "\n</AIM Has Ensemble Weight>\n";
      if (sm.has_ensemble_weight)
        os << "<AIM Ensemble Weight>\n " << setw(23) << sm.weight << "\n</AIM Ensemble Weight>\n";
      os << "<AIM Producer>\n BAGEL\n</AIM Producer>\n";
      os << "<AIM Method>\n " << w.model << "\n</AIM Method>\n";
      if (!sm.symmetry.empty()) os << "<AIM State Symmetry>\n " << sm.symmetry << "\n</AIM State Symmetry>\n";
      if (!sm.spin_sector.empty()) os << "<AIM State Spin Sector>\n " << sm.spin_sector << "\n</AIM State Spin Sector>\n";
      if (!sm.label.empty()) os << "<AIM State Label>\n " << sm.label << "\n</AIM State Label>\n";
      if (!sm.ensemble_label.empty()) os << "<AIM Ensemble Label>\n " << sm.ensemble_label << "\n</AIM Ensemble Label>\n";
      if (!sm.data_status.empty()) os << "<AIM State Data Status>\n " << sm.data_status << "\n</AIM State Data Status>\n";
      os << "</AIM State Identity Record>\n";
    }
    os << "</AIM RDM State Catalog>\n";
  }

  // 1c GAS & RDMs
  if (!w.is_relativistic) {
    if (w.n_gas > 0) {
      os << "<GAS Subspace Specification>\n";
      os << " " << w.n_gas << "  " << w.n_closed << "  " << w.n_act_elec << '\n';
      for (int ig = 0; ig < w.n_gas; ++ig)
        os << " " << w.gas_table[4 * ig + 0] << "  " << w.gas_table[4 * ig + 1]
           << "  " << w.gas_table[4 * ig + 2] << "  " << w.gas_table[4 * ig + 3] << '\n';
      os << "</GAS Subspace Specification>\n";
    }
    if (!w.rdm1_1c.empty()) {
      os << "<State Specific 1-RDMs>\n";
      for (const auto& b1 : w.rdm1_1c) {
        os << "<RDM Block>\n " << b1.state_index << "  " << b1.kind << '\n';
        write_reals(os, b1.re);
        os << "</RDM Block>\n";
      }
      os << "</State Specific 1-RDMs>\n";
    }
    if (!w.rdm2_1c.empty()) {
      const auto* chosen = &w.rdm2_1c.front();
      for (const auto& b2 : w.rdm2_1c) {
        if (b2.state_index == w.target_state) {
          chosen = &b2;
          break;
        }
      }
      os << "<Active 2-RDMs>\n " << w.n_act << '\n';
      write_ints(os, w.active_mo_1based, 10);
      os << "<2RDM Block>\n " << chosen->state_index << '\n';
      write_reals(os, chosen->re);
      os << "</2RDM Block>\n</Active 2-RDMs>\n";
    }
  } else {
    // 4c Relativistic PGA-WFX-2.0 blocks
    os << "<Relativistic 4c and X2C Spinor Blocks>\n";
    os << "<Relativistic Hamiltonian>\n " << w.relativistic_hamiltonian << " " << setprecision(15) << c__
       << "\n</Relativistic Hamiltonian>\n";
    os << "<Speed of Light au>\n " << setprecision(15) << c__ << "\n</Speed of Light au>\n";
    os << "<Nuclear Charge Distribution>\n " << w.nuclear_charge_model << "\n</Nuclear Charge Distribution>\n";
    if (w.nuclear_charge_model == "GAUSSIAN") {
      os << "<Nuclear Gaussian Exponents>\n";
      write_reals(os, w.nuclear_gaussian_exponents);
      os << "</Nuclear Gaussian Exponents>\n";
    }
    os << "<Large Component Primitive Count>\n " << w.prim_l.n_prim << "\n</Large Component Primitive Count>\n";
    os << "<Small Component Primitive Count>\n " << w.prim_s.n_prim << "\n</Small Component Primitive Count>\n";
    if (w.prim_s.n_prim > 0) {
      os << "<Small Component Primitive Centers>\n";
      write_ints(os, w.prim_s.center);
      os << "</Small Component Primitive Centers>\n";
      os << "<Small Component Primitive Types>\n";
      write_ints(os, w.prim_s.wfx_type);
      os << "</Small Component Primitive Types>\n";
      os << "<Small Component Primitive Exponents>\n";
      write_reals(os, w.prim_s.exponent);
      os << "</Small Component Primitive Exponents>\n";
      os << "<Small Component Primitive Exponents Lx Ly Lz>\n";
      for (int i = 0; i < w.prim_s.n_prim; ++i)
        os << " " << setw(6) << w.prim_s.lx[i] << " " << setw(6) << w.prim_s.ly[i] << " " << setw(6) << w.prim_s.lz[i] << '\n';
      os << "</Small Component Primitive Exponents Lx Ly Lz>\n";
    }

    os << "<Kramers Symmetry Mode>\n " << w.kramers_mode << "\n</Kramers Symmetry Mode>\n";
    os << "<Kramers Spinor Count>\n " << w.n_sp << "\n</Kramers Spinor Count>\n";
    os << "<Kramers Pair Spinor Count>\n " << w.n_kp << "\n</Kramers Pair Spinor Count>\n";

    const int npl = w.prim_l.n_prim;
    const int nps = w.prim_s.n_prim;
    os << scientific << setprecision(15);

    os << "<Kramers Spinor Quaternion Coefficients>\n";
    for (int p = 0; p < w.n_kp; ++p) {
      const double* dl = w.sp_large.data() + static_cast<size_t>(2 * p) * static_cast<size_t>(npl) * 4;
      const double* ds = w.sp_small.data() + static_cast<size_t>(2 * p) * static_cast<size_t>(nps) * 4;
      os << "<Kramers Pair>\n " << (p + 1) << " " << setw(23) << w.kp_eig[p] << " " << setw(23) << w.kp_occ[p] << " 1\n";
      os << "<Large Quaternion Q0 Q1 Q2 Q3>\n";
      for (int i = 0; i < npl; ++i)
        os << " " << setw(23) << dl[4 * i + 0] << " " << setw(23) << dl[4 * i + 1]
           << " " << setw(23) << (-dl[4 * i + 2]) << " " << setw(23) << dl[4 * i + 3] << '\n';
      os << "</Large Quaternion Q0 Q1 Q2 Q3>\n";
      if (nps > 0) {
        os << "<Small Quaternion Q0 Q1 Q2 Q3>\n";
        for (int i = 0; i < nps; ++i)
          os << " " << setw(23) << ds[4 * i + 0] << " " << setw(23) << ds[4 * i + 1]
             << " " << setw(23) << (-ds[4 * i + 2]) << " " << setw(23) << ds[4 * i + 3] << '\n';
        os << "</Small Quaternion Q0 Q1 Q2 Q3>\n";
      }
      os << "</Kramers Pair>\n";
    }
    os << "</Kramers Spinor Quaternion Coefficients>\n";

    os << "<Quaternion Kramers Spinor Basis>\n";
    for (int isp = 0; isp < w.n_sp; ++isp) {
      const int pair_1based = isp / 2 + 1;
      const int ksign = (isp % 2 == 0) ? 1 : -1;
      const double* dl = w.sp_large.data() + static_cast<size_t>(isp) * static_cast<size_t>(npl) * 4;
      const double* ds = w.sp_small.data() + static_cast<size_t>(isp) * static_cast<size_t>(nps) * 4;
      os << "<Spinor Number>\n " << (isp + 1) << "\n</Spinor Number>\n";
      os << " " << pair_1based << " " << ksign << " " << setw(23) << w.sp_eig[isp] << " " << setw(23) << w.sp_occ[isp] << " 1\n";
      os << "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n";
      for (int i = 0; i < npl; ++i)
        os << " " << setw(23) << dl[4 * i + 0] << " " << setw(23) << dl[4 * i + 1]
           << " " << setw(23) << dl[4 * i + 2] << " " << setw(23) << dl[4 * i + 3] << '\n';
      os << "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n";
      if (nps > 0) {
        os << "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n";
        for (int i = 0; i < nps; ++i)
          os << " " << setw(23) << ds[4 * i + 0] << " " << setw(23) << ds[4 * i + 1]
             << " " << setw(23) << ds[4 * i + 2] << " " << setw(23) << ds[4 * i + 3] << '\n';
        os << "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n";
      }
    }
    os << "</Quaternion Kramers Spinor Basis>\n";

    if (w.n_gas > 0) {
      os << "<GAS Subspace Specification>\n";
      os << " " << w.n_gas << "  " << (w.n_closed * 2) << "  " << w.n_act_elec << '\n';
      for (int ig = 0; ig < w.n_gas; ++ig)
        os << " " << w.gas_table[4 * ig + 0] << "  " << w.gas_table[4 * ig + 1]
           << "  " << w.gas_table[4 * ig + 2] << "  " << w.gas_table[4 * ig + 3] << '\n';
      os << "</GAS Subspace Specification>\n";
    }

    if (!w.krdm1.empty()) {
      os << "<Kramers State Specific Spinor 1-RDMs>\n";
      for (const auto& b1 : w.krdm1) {
        os << "<KRDM Block>\n " << b1.state_index << "  " << b1.kind << "  " << w.n_sp << '\n';
        os << "<Real Part>\n";
        write_reals(os, b1.re);
        os << "</Real Part>\n<Imag Part>\n";
        write_reals(os, b1.im);
        os << "</Imag Part>\n</KRDM Block>\n";
      }
      os << "</Kramers State Specific Spinor 1-RDMs>\n";
    }

    if (!w.krdm2.empty() && !w.active_spinor_1based.empty()) {
      os << "<Kramers State Specific Active 2-RDMs>\n";
      os << " " << w.krdm2.size() << "  " << w.active_spinor_1based.size() << "  " << w.n_sp << '\n';
      os << "<Active Spinor Map>\n";
      write_ints(os, w.active_spinor_1based, 10);
      os << "</Active Spinor Map>\n";
      for (const auto& b2 : w.krdm2) {
        os << "<K2RDM Block>\n " << b2.state_index << "  " << b2.kind << "  " << w.active_spinor_1based.size() << '\n';
        os << "<Real Part>\n";
        write_reals(os, b2.re);
        os << "</Real Part>\n<Imag Part>\n";
        write_reals(os, b2.im);
        os << "</Imag Part>\n</K2RDM Block>\n";
      }
      os << "</Kramers State Specific Active 2-RDMs>\n";
    }

    os << "</Relativistic 4c and X2C Spinor Blocks>\n";
  }

  os << "<End of WFX File>\n";
  os.flush();
  if (!os)
    throw runtime_error("AIM WFX: write error for " + path);

  if (!opts.quiet)
    cout << "    * Wrote AIM-WFX-3.0 / PGA-WFX-2.0 file: " << path << endl;
  return true;
}

void export_wfx_task(
    const shared_ptr<const PTree>& itree,
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref) {

  if (!ref)
    throw runtime_error("Method \"aim_wfx\" requires a converged Reference");
  AimExportOptions opts;
  opts.state_index = itree->get<int>("state", 1);
  opts.quiet = itree->get<bool>("quiet", false);
  opts.state_spin_sector = itree->get<string>("spin_sector", "");
  const string file = itree->get<string>("file", "bagel.wfx");
  write_wfx(geom, ref, file, opts);
}

bool maybe_auto_export_wfx(
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref,
    const string& input_stem) {

  const char* dir_env = getenv("BAGEL_AIM_EXPORT_DIR");
  if (!dir_env || !dir_env[0] || !geom || !ref)
    return false;

  const char* pfx_env = getenv("BAGEL_AIM_EXPORT_PREFIX");
  const string prefix = (pfx_env && pfx_env[0]) ? string(pfx_env) : (input_stem.empty() ? string("bagel") : input_stem);
  const string fname = (pfx_env && pfx_env[0]) ? (prefix + ".in.wfx") : (prefix + ".wfx");
  const filesystem::path out_path = filesystem::path(dir_env) / fname;

  AimExportOptions opts;
  opts.quiet = true;
  return write_wfx(geom, ref, out_path.string(), opts);
}

} // namespace aim_export
} // namespace bagel
