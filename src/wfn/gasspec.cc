//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: gasspec.cc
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

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <src/wfn/gasspec.h>

BOOST_CLASS_EXPORT_IMPLEMENT(bagel::GASSpec)

using namespace std;
using namespace bagel;

GASSpec::GASSpec(const vector<int>& norb,
                 const vector<int>& min_e,
                 const vector<int>& max_e,
                 const int nact_elec,
                 const bool cumulative,
                 const vector<double>& weights)
  : ngas_(static_cast<int>(norb.size())),
    nact_(accumulate(norb.begin(), norb.end(), 0)),
    nact_elec_(nact_elec),
    cumulative_(cumulative),
    norb_(norb),
    min_e_(min_e),
    max_e_(max_e),
    weights_(weights) {

  if (ngas_ < 1 || ngas_ > MAX_GAS)
    throw runtime_error("GASSpec: N_GAS must be in [1, 8], got " + to_string(ngas_));
  if (static_cast<int>(min_e_.size()) != ngas_ || static_cast<int>(max_e_.size()) != ngas_)
    throw runtime_error("GASSpec: min_e and max_e must have length N_GAS");
  if (nact_ < 0 || nact_ > static_cast<int>(nbit__))
    throw runtime_error("GASSpec: invalid active orbital count " + to_string(nact_));
  if (nact_elec_ < 0 || nact_elec_ > 2 * nact_)
    throw runtime_error("GASSpec: invalid active electron count " + to_string(nact_elec_));

  int cum_cap = 0;
  for (int i = 0; i < ngas_; ++i) {
    if (norb_[i] <= 0)
      throw runtime_error("GASSpec: each GAS subspace must contain at least 1 orbital");
    if (min_e_[i] < 0 || min_e_[i] > max_e_[i])
      throw runtime_error("GASSpec: invalid occupation bounds in GAS " + to_string(i + 1));
    cum_cap += 2 * norb_[i];
    const int cap = cumulative_ ? cum_cap : 2 * norb_[i];
    if (max_e_[i] > cap)
      throw runtime_error("GASSpec: max_e exceeds orbital capacity in GAS " + to_string(i + 1));
    if (cumulative_ && i > 0) {
      if (min_e_[i] < min_e_[i - 1] || max_e_[i] < max_e_[i - 1])
        throw runtime_error("GASSpec: cumulative GAS bounds must be non-decreasing");
    }
  }
  if (cumulative_) {
    if (nact_elec_ < min_e_.back() || nact_elec_ > max_e_.back())
      throw runtime_error("GASSpec: total active electrons outside final cumulative GAS bounds");
  } else {
    const int sum_min = accumulate(min_e_.begin(), min_e_.end(), 0);
    const int sum_max = accumulate(max_e_.begin(), max_e_.end(), 0);
    if (nact_elec_ < sum_min || nact_elec_ > sum_max)
      throw runtime_error("GASSpec: total active electrons incompatible with local GAS bounds");
  }

  build_maps();
}

void GASSpec::build_maps() {
  ranges_.clear();
  orb_to_gas_.assign(nact_, 0);
  int offset = 0;
  for (int i = 0; i < ngas_; ++i) {
    ranges_.emplace_back(offset, offset + norb_[i]);
    for (int p = offset; p < offset + norb_[i]; ++p)
      orb_to_gas_[p] = i;
    offset += norb_[i];
  }
}

vector<double> GASSpec::parse_weights(const shared_ptr<const PTree>& idata, const int nstate) {
  if (nstate <= 0) return {};
  vector<double> w;
  auto wtree = idata->get_child_optional("weights");
  if (wtree) {
    for (auto& node : *wtree)
      w.push_back(lexical_cast<double>(node->data()));
    if (static_cast<int>(w.size()) != nstate)
      throw runtime_error("State-averaging weights length (" + to_string(w.size()) + ") does not match nstate (" + to_string(nstate) + ")");
    double sum = 0.0;
    for (double val : w) {
      if (val < 0.0) throw runtime_error("State-averaging weights must be non-negative");
      sum += val;
    }
    if (sum <= 0.0) throw runtime_error("Sum of state-averaging weights must be positive");
    for (double& val : w) val /= sum;
  } else {
    w.assign(nstate, 1.0 / static_cast<double>(nstate));
  }
  return w;
}

shared_ptr<const GASSpec> GASSpec::from_ptree(
    const shared_ptr<const PTree>& idata,
    const int expected_nact,
    const int nact_elec,
    const int nstate) {

  auto gtree = idata->get_child_optional("gas");
  auto gnorb_tree = idata->get_child_optional("gas_norb");
  if (!gtree && !gnorb_tree)
    return nullptr;

  vector<int> norb, min_e, max_e;
  if (gtree) {
    for (auto& sub : *gtree) {
      norb.push_back(sub->get<int>("norb"));
      min_e.push_back(sub->get<int>("min_e"));
      max_e.push_back(sub->get<int>("max_e"));
    }
  } else {
    for (auto& node : *gnorb_tree)
      norb.push_back(lexical_cast<int>(node->data()));
    auto gmin = idata->get_child("gas_min_e");
    auto gmax = idata->get_child("gas_max_e");
    for (auto& node : *gmin)
      min_e.push_back(lexical_cast<int>(node->data()));
    for (auto& node : *gmax)
      max_e.push_back(lexical_cast<int>(node->data()));
  }

  const int sum_norb = accumulate(norb.begin(), norb.end(), 0);
  if (expected_nact > 0 && sum_norb != expected_nact)
    throw runtime_error("GASSpec: sum of GAS orbital counts (" + to_string(sum_norb) + ") != nact (" + to_string(expected_nact) + ")");

  bool cumulative = true;
  if (idata->get_child_optional("gas_cumulative")) {
    cumulative = idata->get<bool>("gas_cumulative");
  } else {
    bool mono = true;
    for (size_t i = 1; i < min_e.size(); ++i) {
      if (min_e[i] < min_e[i - 1] || max_e[i] < max_e[i - 1]) {
        mono = false;
        break;
      }
    }
    cumulative = mono && !max_e.empty() && (min_e.back() <= nact_elec && nact_elec <= max_e.back()) &&
                 (max_e.back() >= nact_elec);
    // If local bounds happen to sum to nact_elec while last subspace max < nact_elec, treat as local
    if (!max_e.empty() && max_e.back() < nact_elec)
      cumulative = false;
  }

  const vector<double> weights = parse_weights(idata, nstate);
  return make_shared<const GASSpec>(norb, min_e, max_e, nact_elec, cumulative, weights);
}

bool GASSpec::allowed(const bitset<nbit__>& alpha, const bitset<nbit__>& beta) const {
  int running = 0;
  for (int i = 0; i < ngas_; ++i) {
    int local = 0;
    const int p0 = ranges_[i].first;
    const int p1 = ranges_[i].second;
    for (int p = p0; p < p1; ++p)
      local += (alpha[p] ? 1 : 0) + (beta[p] ? 1 : 0);
    running += local;
    const int val = cumulative_ ? running : local;
    if (val < min_e_[i] || val > max_e_[i])
      return false;
  }
  return true;
}

void GASSpec::print_summary() const {
  cout << "    * SA-GASSCF N_GAS : " << ngas_
       << (cumulative_ ? " (cumulative bounds)" : " (per-GAS bounds)") << endl;
  for (int i = 0; i < ngas_; ++i) {
    cout << "      - GAS" << (i + 1) << " : " << setw(3) << norb_[i]
         << " orbs [" << ranges_[i].first + 1 << ".." << ranges_[i].second << "]"
         << ", occ [" << min_e_[i] << ", " << max_e_[i] << "]" << endl;
  }
  if (!weights_.empty()) {
    cout << "      - State weights :";
    for (double w : weights_) cout << " " << fixed << setprecision(4) << w;
    cout << endl;
  }
}
