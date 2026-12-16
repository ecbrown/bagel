//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: aim_direct_bridge.cc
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

#include <src/prop/aim_direct_bridge.h>
#include <src/util/parallel/mpi_interface.h>

#ifdef HAVE_CONFIG_H
#include <bagel_config.h>
#endif

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef BAGEL_AIM_DIRECT
#include <src/prop/aim_direct/aim.h>
#endif

using namespace std;

namespace bagel {
namespace aim_export {

bool aim_direct_is_enabled() {
#ifdef BAGEL_AIM_DIRECT
  return true;
#else
  return false;
#endif
}

void run_aim_direct_task(
    const shared_ptr<const PTree>& itree,
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref) {

  if (!ref || !geom)
    throw runtime_error("Method \"aim_direct\" requires converged Geometry and Reference");

#ifndef BAGEL_AIM_DIRECT
  (void)itree;
  throw runtime_error("BAGEL was configured with AIM_DIRECT=OFF; reconfigure with --enable-aim-direct to use method \"aim_direct\"");
#else
  if (mpi__->rank() != 0)
    return;

  const int state_index = itree->get<int>("state", 1);
  const int threads = itree->get<int>("threads", 0);
  const string iqa_str = itree->get<string>("iqa", "auto");
  const int pop_ints = itree->get<int>("ints", 1);
  const string wfx_in = itree->get<string>("wfx", "bagel.in.wfx");
  const string wfx_out = itree->get<string>("wfx_out", "bagel.out.wfx");
  const string h5_out = itree->get<string>("h5", "bagel.out.aimh5");

  int iqa_mode = AIM_H5_IQA_AUTO;
  if (iqa_str == "off" || iqa_str == "none" || iqa_str == "0")
    iqa_mode = AIM_H5_IQA_OFF;
  else if (iqa_str == "on" || iqa_str == "1")
    iqa_mode = AIM_H5_IQA_ON;

  AimExportOptions opts;
  opts.state_index = state_index;
  opts.quiet = itree->get<bool>("quiet", false);

  aim_ctx* ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, threads);
  if (!ctx)
    throw runtime_error("AIM_DIRECT: failed to create libaim context");

  struct CtxGuard {
    aim_ctx* c;
    ~CtxGuard() { if (c) aim_ctx_destroy(c); }
  } guard{ctx};

  cout << "    * libaim " << aim_version_major() << "." << aim_version_minor() << "." << aim_version_patch()
       << " direct C17 bridge (threads=" << aim_ctx_num_threads(ctx) << ")" << endl;

  write_wfx(geom, ref, wfx_in, opts);

  if (aim_has_hdf5() && aim_h5_is_supported()) {
    write_h5(geom, ref, h5_out, opts);
    int32_t n_cps = 0, n_atoms = 0;
    const int32_t st = aim_h5_run_project(ctx, h5_out.c_str(), iqa_mode, pop_ints, &n_cps, &n_atoms);
    if (st != AIM_OK)
      throw runtime_error("AIM_DIRECT: aim_h5_run_project failed with status " + to_string(st));
    const int32_t ast = aim_wfx_augment_from_h5(wfx_in.c_str(), h5_out.c_str(), wfx_out.c_str());
    if (ast != AIM_OK)
      throw runtime_error("AIM_DIRECT: aim_wfx_augment_from_h5 failed with status " + to_string(ast));
    cout << "    * AIM_DIRECT finished: n_atoms=" << n_atoms << ", n_cps=" << n_cps << ", h5=" << h5_out << endl;
  } else {
    int32_t st = AIM_OK;
    aim_wfn* wfn = aim_wfn_load_wfx_state(wfx_in.c_str(), state_index, 0, &st);
    if (!wfn)
      throw runtime_error("AIM_DIRECT: aim_wfn_load_wfx_state failed with status " + to_string(st));
    const int32_t nat = aim_wfn_natoms(wfn);
    vector<aim_atom_result> atoms_out(static_cast<size_t>(max(1, nat)));
    vector<aim_basin_error> errs_out(static_cast<size_t>(max(1, nat)));
    const int32_t bst = aim_integrate_basins_tol(
        ctx, wfn, 14, 24, 5.0e-5, 3.0e-3, (iqa_mode != AIM_H5_IQA_OFF) ? 1 : 0,
        atoms_out.data(), errs_out.data());
    aim_wfn_destroy(wfn);
    if (bst != AIM_OK)
      throw runtime_error("AIM_DIRECT: aim_integrate_basins_tol failed with status " + to_string(bst));
    cout << "    * AIM_DIRECT WFX basin integration finished for " << nat << " atoms" << endl;
  }
#endif
}

bool maybe_auto_aim_direct(
    const shared_ptr<const Geometry>& geom,
    const shared_ptr<const Reference>& ref,
    const string& input_stem) {

  const char* en = getenv("BAGEL_AIM_DIRECT");
  if (!en || string(en) != "1" || !geom || !ref || !aim_direct_is_enabled())
    return false;

  const char* dir_env = getenv("BAGEL_AIM_EXPORT_DIR");
  const string dir = (dir_env && dir_env[0]) ? string(dir_env) : ".";
  const char* pfx_env = getenv("BAGEL_AIM_EXPORT_PREFIX");
  const string prefix = (pfx_env && pfx_env[0]) ? string(pfx_env) : (input_stem.empty() ? string("bagel") : input_stem);

  auto ptree = make_shared<PTree>();
  ptree->put<string>("wfx", (filesystem::path(dir) / (prefix + ".in.wfx")).string());
  ptree->put<string>("wfx_out", (filesystem::path(dir) / (prefix + ".out.wfx")).string());
  ptree->put<string>("h5", (filesystem::path(dir) / (prefix + ".out.aimh5")).string());
  ptree->put<int>("threads", 0);
  ptree->put<string>("iqa", "auto");
  ptree->put<int>("ints", 1);
  ptree->put<bool>("quiet", true);
  run_aim_direct_task(ptree, geom, ref);
  return true;
}

} // namespace aim_export
} // namespace bagel
