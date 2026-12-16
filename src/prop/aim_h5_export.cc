//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: aim_h5_export.cc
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

#include <src/prop/aim_h5_export.h>
#include <src/util/constants.h>
#include <src/util/parallel/mpi_interface.h>

#ifdef HAVE_CONFIG_H
#include <bagel_config.h>
#endif

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <pthread.h>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef HAVE_AIM_H5
#include <hdf5.h>
#endif

using namespace std;

namespace bagel {
namespace aim_export {

#ifdef HAVE_AIM_H5
namespace {

pthread_once_t g_h5_lock_once = PTHREAD_ONCE_INIT;
pthread_mutex_t g_h5_lock;

void init_h5_lock() {
  pthread_mutexattr_t attr;
  pthread_mutexattr_init(&attr);
  pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
  pthread_mutex_init(&g_h5_lock, &attr);
  pthread_mutexattr_destroy(&attr);
}

struct H5LockGuard {
  H5LockGuard() {
    pthread_once(&g_h5_lock_once, init_h5_lock);
    pthread_mutex_lock(&g_h5_lock);
  }
  ~H5LockGuard() {
    pthread_mutex_unlock(&g_h5_lock);
  }
  H5LockGuard(const H5LockGuard&) = delete;
  H5LockGuard& operator=(const H5LockGuard&) = delete;
};

hid_t h5_group_create(hid_t parent, const char* name) {
  if (parent < 0 || !name) return -1;
  hid_t gcpl = H5Pcreate(H5P_GROUP_CREATE);
  if (gcpl < 0) return -1;
  if (H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED) < 0 ||
      H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED) < 0) {
    H5Pclose(gcpl);
    return -1;
  }
  hid_t gid = H5Gcreate2(parent, name, H5P_DEFAULT, gcpl, H5P_DEFAULT);
  H5Pclose(gcpl);
  return gid;
}

bool h5_put_i32_attr(hid_t obj, const char* name, const int32_t val) {
  if (H5Aexists(obj, name) > 0) H5Adelete(obj, name);
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) return false;
  hid_t aid = H5Acreate2(obj, name, H5T_STD_I32LE, sp, H5P_DEFAULT, H5P_DEFAULT);
  if (aid < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Awrite(aid, H5T_NATIVE_INT32, &val);
  H5Aclose(aid);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_i64_attr(hid_t obj, const char* name, const int64_t val) {
  if (H5Aexists(obj, name) > 0) H5Adelete(obj, name);
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) return false;
  hid_t aid = H5Acreate2(obj, name, H5T_STD_I64LE, sp, H5P_DEFAULT, H5P_DEFAULT);
  if (aid < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Awrite(aid, H5T_NATIVE_INT64, &val);
  H5Aclose(aid);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_str_attr(hid_t obj, const char* name, const string& s) {
  if (H5Aexists(obj, name) > 0) H5Adelete(obj, name);
  const size_t slen = s.size() + 1;
  hid_t tid = H5Tcopy(H5T_C_S1);
  if (tid < 0) return false;
  if (H5Tset_size(tid, slen) < 0 || H5Tset_strpad(tid, H5T_STR_NULLTERM) < 0 || H5Tset_cset(tid, H5T_CSET_UTF8) < 0) {
    H5Tclose(tid);
    return false;
  }
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) { H5Tclose(tid); return false; }
  hid_t aid = H5Acreate2(obj, name, tid, sp, H5P_DEFAULT, H5P_DEFAULT);
  if (aid < 0) { H5Sclose(sp); H5Tclose(tid); return false; }
  const herr_t st = H5Awrite(aid, tid, s.c_str());
  H5Aclose(aid);
  H5Sclose(sp);
  H5Tclose(tid);
  return st >= 0;
}

bool h5_put_i32_scalar(hid_t gid, const char* name, const int32_t val) {
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) return false;
  hid_t did = H5Dcreate2(gid, name, H5T_STD_I32LE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val);
  H5Dclose(did);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_i64_scalar(hid_t gid, const char* name, const int64_t val) {
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) return false;
  hid_t did = H5Dcreate2(gid, name, H5T_STD_I64LE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val);
  H5Dclose(did);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_f64_scalar(hid_t gid, const char* name, const double val) {
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) return false;
  hid_t did = H5Dcreate2(gid, name, H5T_IEEE_F64LE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val);
  H5Dclose(did);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_str_scalar(hid_t gid, const char* name, const string& s) {
  const size_t slen = s.size() + 1;
  hid_t tid = H5Tcopy(H5T_C_S1);
  if (tid < 0) return false;
  if (H5Tset_size(tid, slen) < 0 || H5Tset_strpad(tid, H5T_STR_NULLTERM) < 0 || H5Tset_cset(tid, H5T_CSET_UTF8) < 0) {
    H5Tclose(tid);
    return false;
  }
  hid_t sp = H5Screate(H5S_SCALAR);
  if (sp < 0) { H5Tclose(tid); return false; }
  hid_t did = H5Dcreate2(gid, name, tid, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); H5Tclose(tid); return false; }
  const herr_t st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, s.c_str());
  H5Dclose(did);
  H5Sclose(sp);
  H5Tclose(tid);
  return st >= 0;
}

bool h5_put_i32_arr(hid_t gid, const char* name, int rank, const hsize_t* dims, const int32_t* data) {
  hid_t sp = H5Screate_simple(rank, dims, nullptr);
  if (sp < 0) return false;
  hid_t did = H5Dcreate2(gid, name, H5T_STD_I32LE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
  H5Dclose(did);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_f64_arr(hid_t gid, const char* name, int rank, const hsize_t* dims, const double* data) {
  hid_t sp = H5Screate_simple(rank, dims, nullptr);
  if (sp < 0) return false;
  hid_t did = H5Dcreate2(gid, name, H5T_IEEE_F64LE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); return false; }
  const herr_t st = H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
  H5Dclose(did);
  H5Sclose(sp);
  return st >= 0;
}

bool h5_put_str_arr(hid_t gid, const char* name, const vector<string>& items, size_t width) {
  if (items.empty() || width == 0) return false;
  vector<char> buf(items.size() * width, '\0');
  for (size_t i = 0; i < items.size(); ++i)
    snprintf(buf.data() + i * width, width, "%s", items[i].c_str());
  hid_t tid = H5Tcopy(H5T_C_S1);
  if (tid < 0) return false;
  if (H5Tset_size(tid, width) < 0 || H5Tset_strpad(tid, H5T_STR_NULLTERM) < 0 || H5Tset_cset(tid, H5T_CSET_UTF8) < 0) {
    H5Tclose(tid);
    return false;
  }
  const hsize_t dim = static_cast<hsize_t>(items.size());
  hid_t sp = H5Screate_simple(1, &dim, nullptr);
  if (sp < 0) { H5Tclose(tid); return false; }
  hid_t did = H5Dcreate2(gid, name, tid, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (did < 0) { H5Sclose(sp); H5Tclose(tid); return false; }
  const herr_t st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
  H5Dclose(did);
  H5Sclose(sp);
  H5Tclose(tid);
  return st >= 0;
}

bool h5_write_unrolled_prims(hid_t g_basis, const char* sector_name, const UnrolledPrimitives& p) {
  hid_t gs = h5_group_create(g_basis, sector_name);
  if (gs < 0) return false;
  hid_t gu = h5_group_create(gs, "unrolled_primitives");
  if (gu < 0) { H5Gclose(gs); return false; }

  vector<int32_t> ctr0(static_cast<size_t>(p.n_prim));
  vector<int32_t> lx32(static_cast<size_t>(p.n_prim));
  vector<int32_t> ly32(static_cast<size_t>(p.n_prim));
  vector<int32_t> lz32(static_cast<size_t>(p.n_prim));
  for (int i = 0; i < p.n_prim; ++i) {
    ctr0[i] = static_cast<int32_t>(p.center[i] - 1);
    lx32[i] = static_cast<int32_t>(p.lx[i]);
    ly32[i] = static_cast<int32_t>(p.ly[i]);
    lz32[i] = static_cast<int32_t>(p.lz[i]);
  }
  const hsize_t dp[1] = {static_cast<hsize_t>(p.n_prim)};
  const bool ok =
      h5_put_i32_scalar(gu, "n_primitives", static_cast<int32_t>(p.n_prim)) &&
      h5_put_i32_arr(gu, "center_index", 1, dp, ctr0.data()) &&
      h5_put_i32_arr(gu, "lx", 1, dp, lx32.data()) &&
      h5_put_i32_arr(gu, "ly", 1, dp, ly32.data()) &&
      h5_put_i32_arr(gu, "lz", 1, dp, lz32.data()) &&
      h5_put_f64_arr(gu, "exponents", 1, dp, p.exponent.data());
  H5Gclose(gu);
  H5Gclose(gs);
  return ok;
}

bool h5_write_basis_shell_archive(hid_t g_basis, const char* sector_name, const BasisShellArchive& archive) {
  if (archive.n_records == 0) return archive.n_primitives == 0;
  if (archive.n_records < 0 || archive.n_primitives <= 0 ||
      archive.records.size() != static_cast<size_t>(archive.n_records) * 6u ||
      archive.primitive_offsets.size() != static_cast<size_t>(archive.n_records) + 1u ||
      archive.exponents.size() != static_cast<size_t>(archive.n_primitives) ||
      archive.contraction_coefficients.size() != static_cast<size_t>(archive.n_primitives)) return false;

  hid_t gs = H5Gopen2(g_basis, sector_name, H5P_DEFAULT);
  hid_t gc = gs >= 0 ? h5_group_create(gs, "contracted_shells") : -1;
  if (gs < 0 || gc < 0) {
    if (gc >= 0) H5Gclose(gc);
    if (gs >= 0) H5Gclose(gs);
    return false;
  }

  vector<int32_t> center(static_cast<size_t>(archive.n_records));
  vector<int32_t> angular(static_cast<size_t>(archive.n_records));
  vector<int32_t> cart(static_cast<size_t>(archive.n_records));
  vector<int32_t> group(static_cast<size_t>(archive.n_records));
  vector<int32_t> normalized(static_cast<size_t>(archive.n_records));
  for (int i = 0; i < archive.n_records; ++i) {
    const size_t off = static_cast<size_t>(i) * 6u;
    center[i] = static_cast<int32_t>(archive.records[off] - 1);
    angular[i] = static_cast<int32_t>(archive.records[off + 1u]);
    cart[i] = static_cast<int32_t>(archive.records[off + 2u]);
    group[i] = static_cast<int32_t>(archive.records[off + 3u]);
    normalized[i] = static_cast<int32_t>(archive.records[off + 4u]);
    if (archive.records[off + 5u] != archive.primitive_offsets[static_cast<size_t>(i) + 1u] -
                                         archive.primitive_offsets[static_cast<size_t>(i)]) {
      H5Gclose(gc);
      H5Gclose(gs);
      return false;
    }
  }
  vector<int32_t> offsets(archive.primitive_offsets.begin(), archive.primitive_offsets.end());
  const hsize_t ds[1] = {static_cast<hsize_t>(archive.n_records)};
  const hsize_t doff[1] = {static_cast<hsize_t>(archive.n_records) + 1u};
  const hsize_t dp[1] = {static_cast<hsize_t>(archive.n_primitives)};
  const bool ok = h5_put_i32_scalar(gc, "n_shell_records", static_cast<int32_t>(archive.n_records)) &&
                  h5_put_i32_scalar(gc, "n_primitives", static_cast<int32_t>(archive.n_primitives)) &&
                  h5_put_i32_arr(gc, "center_index", 1, ds, center.data()) &&
                  h5_put_i32_arr(gc, "angular_momentum", 1, ds, angular.data()) &&
                  h5_put_i32_arr(gc, "is_cartesian", 1, ds, cart.data()) &&
                  h5_put_i32_arr(gc, "group_index", 1, ds, group.data()) &&
                  h5_put_i32_arr(gc, "coefficients_are_normalized", 1, ds, normalized.data()) &&
                  h5_put_i32_arr(gc, "primitive_offsets", 1, doff, offsets.data()) &&
                  h5_put_f64_arr(gc, "exponents", 1, dp, archive.exponents.data()) &&
                  h5_put_f64_arr(gc, "contraction_coefficients", 1, dp, archive.contraction_coefficients.data());
  H5Gclose(gc);
  H5Gclose(gs);
  return ok;
}

bool h5_write_state_catalog(hid_t g_rdm, const ExtractedWavefunction& w) {
  if (!w.is_relativistic || w.states.empty()) return true;
  if (!h5_put_i32_scalar(g_rdm, "schema_version", 1)) return false;
  hid_t states = h5_group_create(g_rdm, "state_catalog");
  hid_t tensors = h5_group_create(g_rdm, "tensors");
  hid_t roots = h5_group_create(g_rdm, "basis_roots");
  hid_t maps = h5_group_create(g_rdm, "basis_maps");
  hid_t coverage = h5_group_create(g_rdm, "coverage");
  bool ok = states >= 0 && tensors >= 0 && roots >= 0 && maps >= 0 && coverage >= 0;
  const int64_t nstates = static_cast<int64_t>(w.states.size());
  if (ok) ok = h5_put_i64_attr(states, "record_count", nstates) &&
               h5_put_i64_attr(tensors, "record_count", 0) &&
               h5_put_i64_attr(roots, "record_count", 0) &&
               h5_put_i64_attr(maps, "record_count", 0) &&
               h5_put_i64_attr(coverage, "record_count", 0);

  for (size_t i = 0; ok && i < w.states.size(); ++i) {
    const StateMetaEntry& sm = w.states[i];
    char name[40];
    snprintf(name, sizeof(name), "state_%020zu", i);
    hid_t state = h5_group_create(states, name);
    hid_t links = state >= 0 ? h5_group_create(state, "links") : -1;
    const int64_t state_id = static_cast<int64_t>(sm.state_index - 1);
    ok = state >= 0 && links >= 0 &&
         h5_put_i64_scalar(state, "state_id", state_id) &&
         h5_put_i32_scalar(state, "has_native_root", sm.has_native_root ? 1 : 0) &&
         h5_put_i32_scalar(state, "has_ensemble_id", sm.has_ensemble_id ? 1 : 0) &&
         h5_put_i32_scalar(state, "has_ensemble_member", sm.has_ensemble_member ? 1 : 0) &&
         h5_put_i32_scalar(state, "has_multiplicity", sm.has_multiplicity ? 1 : 0) &&
         h5_put_i32_scalar(state, "has_spin_projection", 0) &&
         h5_put_i32_scalar(state, "has_energy", sm.has_energy ? 1 : 0) &&
         h5_put_i32_scalar(state, "has_ensemble_weight", sm.has_ensemble_weight ? 1 : 0) &&
         h5_put_i32_scalar(state, "solved", sm.solved ? 1 : 0) &&
         h5_put_i32_scalar(state, "converged", sm.converged ? 1 : 0) &&
         h5_put_i32_scalar(state, "selected", sm.selected ? 1 : 0) &&
         h5_put_str_scalar(state, "producer", "BAGEL") &&
         h5_put_str_scalar(state, "method", w.model) &&
         h5_put_str_scalar(state, "label", sm.label) &&
         h5_put_i64_attr(links, "record_count", 0);
    if (ok && sm.has_native_root)
      ok = h5_put_i64_scalar(state, "native_root", sm.native_root) &&
           h5_put_i32_scalar(state, "root_index_base", sm.root_index_base) &&
           h5_put_i32_scalar(state, "root_resolved", sm.root_resolved ? 1 : 0);
    if (ok && sm.has_ensemble_id)
      ok = h5_put_i64_scalar(state, "ensemble_id", sm.ensemble_id);
    if (ok && sm.has_ensemble_member)
      ok = h5_put_i32_scalar(state, "ensemble_member", sm.ensemble_member ? 1 : 0);
    if (ok && sm.has_multiplicity)
      ok = h5_put_i32_scalar(state, "multiplicity", sm.mult);
    if (ok && sm.has_energy)
      ok = h5_put_f64_scalar(state, "energy_hartree", sm.energy);
    if (ok && sm.has_ensemble_weight)
      ok = h5_put_f64_scalar(state, "ensemble_weight", sm.weight);
    if (ok && !sm.symmetry.empty()) ok = h5_put_str_scalar(state, "symmetry", sm.symmetry);
    if (ok && !sm.spin_sector.empty()) ok = h5_put_str_scalar(state, "spin_sector", sm.spin_sector);
    if (ok && !sm.ensemble_label.empty()) ok = h5_put_str_scalar(state, "ensemble_label", sm.ensemble_label);
    if (ok && !sm.data_status.empty()) ok = h5_put_str_scalar(state, "data_status", sm.data_status);
    if (links >= 0) H5Gclose(links);
    if (state >= 0) H5Gclose(state);
  }
  if (coverage >= 0) H5Gclose(coverage);
  if (maps >= 0) H5Gclose(maps);
  if (roots >= 0) H5Gclose(roots);
  if (tensors >= 0) H5Gclose(tensors);
  if (states >= 0) H5Gclose(states);
  return ok;
}

} // namespace
#endif

bool aim_h5_is_supported() {
#ifdef HAVE_AIM_H5
  return true;
#else
  return false;
#endif
}

bool write_h5(
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref,
    const string& path,
    const AimExportOptions& opts) {

  if (mpi__->rank() != 0)
    return true;

#ifndef HAVE_AIM_H5
  (void)geom;
  (void)ref;
  (void)path;
  (void)opts;
  throw runtime_error("AIM HDF5 exporter was not built into this BAGEL binary (HAVE_AIM_H5 disabled)");
#else
  const ExtractedWavefunction w = extract_wavefunction(geom, ref, opts);

  const filesystem::path fpath(path);
  if (fpath.has_parent_path())
    filesystem::create_directories(fpath.parent_path());

  H5LockGuard lock;

  hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
  hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
  if (fapl < 0 || fcpl < 0) {
    if (fapl >= 0) H5Pclose(fapl);
    if (fcpl >= 0) H5Pclose(fcpl);
    throw runtime_error("AIM HDF5: failed to create HDF5 property lists");
  }
  if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0 ||
      H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED) < 0 ||
      H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED) < 0) {
    H5Pclose(fapl);
    H5Pclose(fcpl);
    throw runtime_error("AIM HDF5: failed to configure H5F_LIBVER_V110 bounds");
  }

  hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, fcpl, fapl);
  H5Pclose(fapl);
  H5Pclose(fcpl);
  if (fid < 0)
    throw runtime_error("AIM HDF5: failed to create file " + path);

  bool ok =
      h5_put_i32_attr(fid, "index_base", 0) &&
      h5_put_str_attr(fid, "format", "aim_h5") &&
      h5_put_str_attr(fid, "format_name", "AIM HDF5") &&
      h5_put_str_attr(fid, "format_version", "1.0.0") &&
      h5_put_str_attr(fid, "units", "hartree_atomic_units") &&
      h5_put_str_attr(fid, "title", w.title) &&
      h5_put_str_attr(fid, "source_format", w.is_relativistic ? "PGA-WFX-2.0" : "AIM-WFX-3.0");

  // Create all 14 canonical top-level groups
  hid_t g_geom   = ok ? h5_group_create(fid, "geometry") : -1;
  hid_t g_sys    = ok ? h5_group_create(fid, "system") : -1;
  hid_t g_bas    = ok ? h5_group_create(fid, "basis") : -1;
  hid_t g_orb    = ok ? h5_group_create(fid, "orbitals") : -1;
  hid_t g_rdm    = ok ? h5_group_create(fid, "rdm") : -1;
  hid_t g_fld    = ok ? h5_group_create(fid, "fields") : -1;
  hid_t g_mc     = ok ? h5_group_create(fid, "multicomponent") : -1;
  hid_t g_int    = ok ? h5_group_create(fid, "integrals") : -1;
  hid_t g_approx = ok ? h5_group_create(fid, "approx_density") : -1;
  hid_t g_aim    = ok ? h5_group_create(fid, "aim") : -1;
  hid_t g_meta   = ok ? h5_group_create(fid, "metadata") : -1;
  hid_t g_traj   = ok ? h5_group_create(fid, "trajectory") : -1;
  hid_t g_resp   = ok ? h5_group_create(fid, "response") : -1;
  hid_t g_pass   = ok ? h5_group_create(fid, "wfx_passthrough") : -1;

  if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_orb < 0 || g_rdm < 0 || g_fld < 0 ||
      g_mc < 0 || g_int < 0 || g_approx < 0 || g_aim < 0 || g_meta < 0 ||
      g_traj < 0 || g_resp < 0 || g_pass < 0) {
    ok = false;
  }

  // Scaffold status metadata for downstream AIM solver stages
  if (ok) {
    ok = h5_put_i32_scalar(g_int, "has_integrals", 0) &&
         h5_put_i32_attr(g_approx, "present", 0) &&
         h5_put_str_scalar(g_aim, "status", "pending") &&
         h5_put_i32_scalar(g_aim, "has_topology", 0) &&
         h5_put_i32_scalar(g_aim, "has_basins", 0) &&
         h5_put_i32_scalar(g_aim, "has_iqa", 0) &&
         h5_put_str_scalar(g_meta, "producer", "BAGEL") &&
         h5_put_str_scalar(g_meta, "format_version", "1.0.0") &&
         h5_put_str_scalar(g_meta, "molecule_title", w.title) &&
         h5_put_str_scalar(g_meta, "wfx_source_tag", w.is_relativistic ? "PGA-WFX-2.0  BAGEL" : "AIM-WFX-3.0  BAGEL");
  }

  // /geometry
  if (ok) {
    vector<double> at_num_f64(static_cast<size_t>(w.n_atoms));
    for (int i = 0; i < w.n_atoms; ++i)
      at_num_f64[i] = static_cast<double>(w.atomic_numbers[i]);
    const hsize_t da[1] = {static_cast<hsize_t>(w.n_atoms)};
    const hsize_t dc[2] = {static_cast<hsize_t>(w.n_atoms), 3};
    ok = h5_put_i32_scalar(g_geom, "n_atoms", static_cast<int32_t>(w.n_atoms)) &&
         h5_put_f64_arr(g_geom, "atomic_numbers", 1, da, at_num_f64.data()) &&
         h5_put_f64_arr(g_geom, "nuclear_charges", 1, da, w.nuclear_charges.data()) &&
         h5_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, w.atom_xyz.data()) &&
         h5_put_str_scalar(g_geom, "nuclear_charge_model", w.nuclear_charge_model) &&
         h5_put_f64_arr(g_geom, "nuclear_gaussian_exponents", 1, da, w.nuclear_gaussian_exponents.data()) &&
         h5_put_str_arr(g_geom, "atom_names", w.atom_names, 16u);
  }

  // /system
  if (ok) {
    ok = h5_put_str_scalar(g_sys, "title", w.title) &&
         h5_put_str_scalar(g_sys, "keywords", "GTO") &&
         h5_put_str_scalar(g_sys, "model", w.model) &&
         h5_put_f64_scalar(g_sys, "net_charge", w.net_charge) &&
         h5_put_f64_scalar(g_sys, "n_electrons", static_cast<double>(w.n_elec)) &&
         h5_put_i32_scalar(g_sys, "n_alpha_electrons", static_cast<int32_t>(w.n_alpha)) &&
         h5_put_i32_scalar(g_sys, "n_beta_electrons", static_cast<int32_t>(w.n_beta)) &&
         h5_put_i32_scalar(g_sys, "multiplicity", static_cast<int32_t>(w.multiplicity)) &&
         h5_put_i32_scalar(g_sys, "n_perturbations", 0) &&
         h5_put_f64_scalar(g_sys, "energy_hartree", w.total_energy) &&
         h5_put_f64_scalar(g_sys, "virial_ratio", w.virial_ratio) &&
         h5_put_i32_scalar(g_sys, "is_four_component", w.is_relativistic ? 1 : 0) &&
         h5_put_i32_scalar(g_sys, "is_spinor", w.is_relativistic ? 1 : 0) &&
         h5_put_i32_scalar(g_sys, "is_spin_free", w.is_relativistic ? 0 : 1) &&
         h5_put_f64_scalar(g_sys, "c_au", c__) &&
         h5_put_i32_scalar(g_sys, "pair_density_unavailable", 0) &&
         h5_put_i32_scalar(g_sys, "no_exchange", 0);
    if (ok && w.is_relativistic) {
      ok = h5_put_str_scalar(g_sys, "kramers_symmetry_mode", w.kramers_mode) &&
           h5_put_str_scalar(g_sys, "relativistic_hamiltonian", w.relativistic_hamiltonian) &&
           h5_put_str_scalar(g_sys, "pga_extended_wfx_version", "PGA-WFX-2.0  BAGEL") &&
           h5_put_str_scalar(g_sys, "aim_extended_wfx_version", "AIM-WFX-3.0  BAGEL");
    } else if (ok) {
      ok = h5_put_str_scalar(g_sys, "aim_extended_wfx_version", "AIM-WFX-3.0  BAGEL");
    }
  }

  // /fields
  if (ok) {
    const hsize_t d3[1] = {3};
    ok = h5_put_i32_scalar(g_fld, "has_ext_field_frame", 0) &&
         h5_put_f64_arr(g_fld, "ext_efield_au", 1, d3, w.efield.data()) &&
         h5_put_f64_arr(g_fld, "ext_bfield_au", 1, d3, w.bfield.data()) &&
         h5_put_f64_arr(g_fld, "ext_vector_potential_au", 1, d3, w.vec_pot.data()) &&
         h5_put_f64_arr(g_fld, "field_gauge_origin_au", 1, d3, w.gauge_origin.data()) &&
         h5_put_i32_scalar(g_fld, "london_giao", w.has_london ? 1 : 0);
  }

  // /basis + /orbitals + /rdm
  if (ok && !w.is_relativistic) {
    ok = h5_write_unrolled_prims(g_bas, "electronic_scalar", w.prim_l) &&
         h5_write_basis_shell_archive(g_bas, "electronic_scalar", w.basis_shell_l);
    if (ok) {
      const hsize_t d_no[1] = {static_cast<hsize_t>(w.n_mo_occ)};
      const hsize_t d_mc[2] = {static_cast<hsize_t>(w.n_mo_occ), static_cast<hsize_t>(w.prim_l.n_prim)};
      const hsize_t d_ex[2] = {static_cast<hsize_t>(w.n_mo_total), static_cast<hsize_t>(w.prim_l.n_prim)};
      ok = h5_put_i32_scalar(g_orb, "mo_count", static_cast<int32_t>(w.n_mo_occ)) &&
           h5_put_f64_arr(g_orb, "occupations", 1, d_no, w.mo_occ.data()) &&
           h5_put_f64_arr(g_orb, "energies_hartree", 1, d_no, w.mo_ene.data()) &&
           h5_put_f64_arr(g_orb, "prim_coeffs_re", 2, d_mc, w.mo_coeff.data()) &&
           h5_put_str_arr(g_orb, "spin_types", vector<string>(w.mo_spin.begin(), w.mo_spin.begin() + w.n_mo_occ), 16u) &&
           h5_put_i32_scalar(g_orb, "extended_mo_count", static_cast<int32_t>(w.n_mo_total)) &&
           h5_put_f64_arr(g_orb, "extended_prim_coeffs_re", 2, d_ex, w.mo_coeff.data());
    }

    if (ok && !w.rdm1_1c.empty()) {
      hid_t gss = h5_group_create(g_rdm, "state_specific_1rdm");
      if (gss < 0) {
        ok = false;
      } else {
        const int32_t nblk = static_cast<int32_t>(w.rdm1_1c.size());
        const size_t n2 = static_cast<size_t>(w.n_mo_total) * static_cast<size_t>(w.n_mo_total);
        vector<int32_t> st_idx(static_cast<size_t>(nblk));
        vector<string> kinds(static_cast<size_t>(nblk));
        vector<double> mats(static_cast<size_t>(nblk) * n2);
        for (int32_t b = 0; b < nblk; ++b) {
          st_idx[b] = static_cast<int32_t>(w.rdm1_1c[b].state_index - 1);
          kinds[b] = w.rdm1_1c[b].kind;
          copy_n(w.rdm1_1c[b].re.data(), n2, mats.data() + static_cast<size_t>(b) * n2);
        }
        const hsize_t db1[1] = {static_cast<hsize_t>(nblk)};
        const hsize_t dm3[3] = {static_cast<hsize_t>(nblk), static_cast<hsize_t>(w.n_mo_total), static_cast<hsize_t>(w.n_mo_total)};
        ok = h5_put_i32_scalar(gss, "block_count", nblk) &&
             h5_put_i32_scalar(gss, "dimension", static_cast<int32_t>(w.n_mo_total)) &&
             h5_put_i32_arr(gss, "state_index", 1, db1, st_idx.data()) &&
             h5_put_str_arr(gss, "kind", kinds, 32u) &&
             h5_put_f64_arr(gss, "matrices", 3, dm3, mats.data());
        H5Gclose(gss);
      }
    }

    if (ok && !w.rdm2_1c.empty() && !w.active_mo_1based.empty()) {
      hid_t ga2 = h5_group_create(g_rdm, "active_2rdm");
      if (ga2 < 0) {
        ok = false;
      } else {
        const int32_t n_act = static_cast<int32_t>(w.active_mo_1based.size());
        const int32_t nblk = static_cast<int32_t>(w.rdm2_1c.size());
        const size_t n4 = static_cast<size_t>(n_act) * n_act * n_act * n_act;
        vector<int32_t> aidx0(static_cast<size_t>(n_act));
        for (int32_t u = 0; u < n_act; ++u)
          aidx0[u] = static_cast<int32_t>(w.active_mo_1based[u] - 1);
        vector<int32_t> st_idx(static_cast<size_t>(nblk));
        vector<double> tens(static_cast<size_t>(nblk) * n4);
        for (int32_t b = 0; b < nblk; ++b) {
          st_idx[b] = static_cast<int32_t>(w.rdm2_1c[b].state_index - 1);
          copy_n(w.rdm2_1c[b].re.data(), n4, tens.data() + static_cast<size_t>(b) * n4);
        }
        const hsize_t da[1] = {static_cast<hsize_t>(n_act)};
        const hsize_t db1[1] = {static_cast<hsize_t>(nblk)};
        const hsize_t dt2[2] = {static_cast<hsize_t>(nblk), static_cast<hsize_t>(n4)};
        ok = h5_put_i32_scalar(ga2, "n_active", n_act) &&
             h5_put_i32_arr(ga2, "active_mo_indices", 1, da, aidx0.data()) &&
             h5_put_i32_scalar(ga2, "block_count", nblk) &&
             h5_put_i32_arr(ga2, "state_index", 1, db1, st_idx.data()) &&
             h5_put_f64_arr(ga2, "tensors", 2, dt2, tens.data());
        H5Gclose(ga2);
      }
    }

  } else if (ok) {
    // 4c electronic_large + electronic_small + /orbitals/spinor_basis + kramers_1rdm + kramers_active_2rdm
    ok = h5_write_unrolled_prims(g_bas, "electronic_large", w.prim_l) &&
         h5_write_basis_shell_archive(g_bas, "electronic_large", w.basis_shell_l);
    if (ok && w.prim_s.n_prim > 0)
      ok = h5_write_unrolled_prims(g_bas, "electronic_small", w.prim_s) &&
           h5_write_basis_shell_archive(g_bas, "electronic_small", w.basis_shell_s);

    if (ok) {
      const hsize_t d_no[1] = {static_cast<hsize_t>(w.n_mo_occ)};
      const hsize_t d_mc[2] = {static_cast<hsize_t>(w.n_mo_occ), static_cast<hsize_t>(w.prim_l.n_prim)};
      ok = h5_put_i32_scalar(g_orb, "mo_count", static_cast<int32_t>(w.n_mo_occ)) &&
           h5_put_f64_arr(g_orb, "occupations", 1, d_no, w.mo_occ.data()) &&
           h5_put_f64_arr(g_orb, "energies_hartree", 1, d_no, w.mo_ene.data()) &&
           h5_put_f64_arr(g_orb, "prim_coeffs_re", 2, d_mc, w.mo_coeff.data()) &&
           h5_put_i32_scalar(g_orb, "n_spinors", static_cast<int32_t>(w.n_sp)) &&
           h5_put_i32_scalar(g_orb, "n_kramers_pairs", static_cast<int32_t>(w.n_kp));
    }

    if (ok) {
      hid_t gspb = h5_group_create(g_orb, "spinor_basis");
      if (gspb < 0) {
        ok = false;
      } else {
        vector<int32_t> pair_idx(static_cast<size_t>(w.n_sp));
        vector<int32_t> kpartner(static_cast<size_t>(w.n_sp));
        vector<int32_t> sclass(static_cast<size_t>(w.n_sp), 1);
        for (int s = 0; s < w.n_sp; ++s) {
          pair_idx[s] = static_cast<int32_t>(s / 2);
          kpartner[s] = (s % 2 == 0) ? 1 : -1;
        }
        const hsize_t ds1[1] = {static_cast<hsize_t>(w.n_sp)};
        const hsize_t d_la[3] = {static_cast<hsize_t>(w.n_sp), static_cast<hsize_t>(w.prim_l.n_prim), 4};
        ok = h5_put_i32_arr(gspb, "pair_index", 1, ds1, pair_idx.data()) &&
             h5_put_i32_arr(gspb, "kramers_partner", 1, ds1, kpartner.data()) &&
             h5_put_f64_arr(gspb, "energies_hartree", 1, ds1, w.sp_eig.data()) &&
             h5_put_f64_arr(gspb, "occupations", 1, ds1, w.sp_occ.data()) &&
             h5_put_i32_arr(gspb, "shell_class", 1, ds1, sclass.data()) &&
             h5_put_f64_arr(gspb, "large_alpha_beta_re_im", 3, d_la, w.sp_large.data());
        if (ok && w.prim_s.n_prim > 0) {
          const hsize_t d_sa[3] = {static_cast<hsize_t>(w.n_sp), static_cast<hsize_t>(w.prim_s.n_prim), 4};
          ok = h5_put_f64_arr(gspb, "small_alpha_beta_re_im", 3, d_sa, w.sp_small.data());
        }
        H5Gclose(gspb);
      }
    }

    if (ok && !w.krdm1.empty()) {
      hid_t gk1 = h5_group_create(g_rdm, "kramers_1rdm");
      if (gk1 < 0) {
        ok = false;
      } else {
        const int32_t nblk = static_cast<int32_t>(w.krdm1.size());
        const size_t nmat = static_cast<size_t>(w.n_sp) * static_cast<size_t>(w.n_sp);
        vector<int32_t> st_idx(static_cast<size_t>(nblk));
        vector<int32_t> dim_a(static_cast<size_t>(nblk), static_cast<int32_t>(w.n_sp));
        vector<string> kinds(static_cast<size_t>(nblk));
        vector<double> dre(static_cast<size_t>(nblk) * nmat);
        vector<double> dim(static_cast<size_t>(nblk) * nmat);
        for (int32_t b = 0; b < nblk; ++b) {
          st_idx[b] = static_cast<int32_t>(w.krdm1[b].state_index - 1);
          kinds[b] = w.krdm1[b].kind;
          copy_n(w.krdm1[b].re.data(), nmat, dre.data() + static_cast<size_t>(b) * nmat);
          copy_n(w.krdm1[b].im.data(), nmat, dim.data() + static_cast<size_t>(b) * nmat);
        }
        const hsize_t db1[1] = {static_cast<hsize_t>(nblk)};
        const hsize_t dm3[3] = {static_cast<hsize_t>(nblk), static_cast<hsize_t>(w.n_sp), static_cast<hsize_t>(w.n_sp)};
        ok = h5_put_i32_scalar(gk1, "block_count", nblk) &&
             h5_put_i32_arr(gk1, "state_index", 1, db1, st_idx.data()) &&
             h5_put_str_arr(gk1, "kind", kinds, 64u) &&
             h5_put_i32_arr(gk1, "dimension", 1, db1, dim_a.data()) &&
             h5_put_f64_arr(gk1, "re", 3, dm3, dre.data()) &&
             h5_put_f64_arr(gk1, "im", 3, dm3, dim.data());
        H5Gclose(gk1);
      }
    }

    if (ok && !w.krdm2.empty() && !w.active_spinor_1based.empty()) {
      hid_t gk2 = h5_group_create(g_rdm, "kramers_active_2rdm");
      if (gk2 < 0) {
        ok = false;
      } else {
        const int32_t n_act = static_cast<int32_t>(w.active_spinor_1based.size());
        const int32_t nblk = static_cast<int32_t>(w.krdm2.size());
        const size_t n4 = static_cast<size_t>(n_act) * n_act * n_act * n_act;
        vector<int32_t> amap(static_cast<size_t>(n_act));
        for (int32_t u = 0; u < n_act; ++u)
          amap[u] = static_cast<int32_t>(w.active_spinor_1based[u] - 1);
        vector<int32_t> st_idx(static_cast<size_t>(nblk));
        vector<string> kinds(static_cast<size_t>(nblk));
        vector<double> kre(static_cast<size_t>(nblk) * n4);
        vector<double> kim(static_cast<size_t>(nblk) * n4);
        for (int32_t b = 0; b < nblk; ++b) {
          st_idx[b] = static_cast<int32_t>(w.krdm2[b].state_index - 1);
          kinds[b] = w.krdm2[b].kind;
          copy_n(w.krdm2[b].re.data(), n4, kre.data() + static_cast<size_t>(b) * n4);
          copy_n(w.krdm2[b].im.data(), n4, kim.data() + static_cast<size_t>(b) * n4);
        }
        const hsize_t dam[1] = {static_cast<hsize_t>(n_act)};
        const hsize_t db1[1] = {static_cast<hsize_t>(nblk)};
        const hsize_t d2r[2] = {static_cast<hsize_t>(nblk), static_cast<hsize_t>(n4)};
        ok = h5_put_i32_scalar(gk2, "n_roots", static_cast<int32_t>(w.states.size())) &&
             h5_put_i32_scalar(gk2, "n_active", n_act) &&
             h5_put_i32_scalar(gk2, "n_spinors", static_cast<int32_t>(w.n_sp)) &&
             h5_put_i32_arr(gk2, "active_spinor_map", 1, dam, amap.data()) &&
             h5_put_i32_scalar(gk2, "block_count", nblk) &&
             h5_put_i32_arr(gk2, "state_index", 1, db1, st_idx.data()) &&
             h5_put_str_arr(gk2, "kind", kinds, 64u) &&
             h5_put_f64_arr(gk2, "re", 2, d2r, kre.data()) &&
             h5_put_f64_arr(gk2, "im", 2, d2r, kim.data());
        H5Gclose(gk2);
      }
    }
  }

  // Optional /rdm/gas_subspace and /rdm/state_ensemble structured metadata
  if (ok && w.n_gas > 0) {
    hid_t g_gas = h5_group_create(g_rdm, "gas_subspace");
    if (g_gas < 0) {
      ok = false;
    } else {
      const int32_t hdr[3] = {
          static_cast<int32_t>(w.n_gas),
          static_cast<int32_t>(w.is_relativistic ? w.n_closed * 2 : w.n_closed),
          static_cast<int32_t>(w.n_act_elec)};
      vector<int32_t> tbl32(w.gas_table.begin(), w.gas_table.end());
      const hsize_t dh[1] = {3};
      const hsize_t dt[2] = {static_cast<hsize_t>(w.n_gas), 4};
      ok = h5_put_i32_arr(g_gas, "header", 1, dh, hdr) &&
           h5_put_i32_arr(g_gas, "table", 2, dt, tbl32.data());
      H5Gclose(g_gas);
    }
  }
  if (ok && !w.states.empty()) {
    hid_t g_ens = h5_group_create(g_rdm, "state_ensemble");
    if (g_ens < 0) {
      ok = false;
    } else {
      const size_t nst = w.states.size();
      vector<int32_t> idx(nst), mult(nst), irrep(nst);
      vector<double> wgt(nst), ene(nst);
      vector<string> lbl(nst);
      for (size_t i = 0; i < nst; ++i) {
        idx[i] = static_cast<int32_t>(w.states[i].state_index - 1);
        mult[i] = static_cast<int32_t>(w.states[i].mult);
        irrep[i] = static_cast<int32_t>(w.states[i].irrep);
        wgt[i] = w.states[i].weight;
        ene[i] = w.states[i].energy;
        lbl[i] = w.states[i].label;
      }
      const hsize_t dn[1] = {static_cast<hsize_t>(nst)};
      ok = h5_put_i32_scalar(g_ens, "n_states", static_cast<int32_t>(nst)) &&
           h5_put_i32_arr(g_ens, "state_index", 1, dn, idx.data()) &&
           h5_put_i32_arr(g_ens, "multiplicity", 1, dn, mult.data()) &&
           h5_put_i32_arr(g_ens, "irrep", 1, dn, irrep.data()) &&
           h5_put_f64_arr(g_ens, "weights", 1, dn, wgt.data()) &&
           h5_put_f64_arr(g_ens, "energies_hartree", 1, dn, ene.data()) &&
           h5_put_str_arr(g_ens, "labels", lbl, 64u);
      H5Gclose(g_ens);
    }
  }

  if (ok) ok = h5_write_state_catalog(g_rdm, w);

  auto close_g = [](hid_t& g) { if (g >= 0) { H5Gclose(g); g = -1; } };
  close_g(g_pass); close_g(g_resp); close_g(g_traj); close_g(g_meta);
  close_g(g_aim);  close_g(g_approx); close_g(g_int); close_g(g_mc);
  close_g(g_fld);  close_g(g_rdm);  close_g(g_orb);  close_g(g_bas);
  close_g(g_sys);  close_g(g_geom);
  H5Fflush(fid, H5F_SCOPE_GLOBAL);
  H5Fclose(fid);

  if (!ok)
    throw runtime_error("AIM HDF5: error writing datasets to " + path);

  if (!opts.quiet)
    cout << "    * Wrote canonical 14-group AIM HDF5 V110 file: " << path << endl;
  return true;
#endif
}

void export_h5_task(
    const shared_ptr<const PTree>& itree,
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref) {

  if (!ref)
    throw runtime_error("Method \"aim_h5\" requires a converged Reference");
  AimExportOptions opts;
  opts.state_index = itree->get<int>("state", 1);
  opts.quiet = itree->get<bool>("quiet", false);
  opts.state_spin_sector = itree->get<string>("spin_sector", "");
  const string file = itree->get<string>("file", "bagel.in.aimh5");
  write_h5(geom, ref, file, opts);
}

bool maybe_auto_export_h5(
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref,
    const string& input_stem) {

  const char* dir_env = getenv("BAGEL_AIM_EXPORT_DIR");
  if (!dir_env || !dir_env[0] || !geom || !ref || !aim_h5_is_supported())
    return false;

  const char* pfx_env = getenv("BAGEL_AIM_EXPORT_PREFIX");
  const string prefix = (pfx_env && pfx_env[0]) ? string(pfx_env) : (input_stem.empty() ? string("bagel") : input_stem);
  const string fname = prefix + ".in.aimh5";
  const filesystem::path out_path = filesystem::path(dir_env) / fname;

  AimExportOptions opts;
  opts.quiet = true;
  return write_h5(geom, ref, out_path.string(), opts);
}

} // namespace aim_export
} // namespace bagel
