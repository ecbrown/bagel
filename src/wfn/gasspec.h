//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: gasspec.h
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

#ifndef __BAGEL_WFN_GASSPEC_H
#define __BAGEL_WFN_GASSPEC_H

#include <bitset>
#include <memory>
#include <utility>
#include <vector>
#include <src/util/constants.h>
#include <src/util/input/input.h>
#include <src/util/serialization.h>

namespace bagel {

/// Generalized Active Space (GAS, N_GAS = 1..8) subspace specification and state-averaging weights.
class GASSpec {
  public:
    static constexpr int MAX_GAS = 8;

  protected:
    int ngas_;
    int nact_;
    int nact_elec_;
    bool cumulative_;
    std::vector<int> norb_;
    std::vector<int> min_e_;
    std::vector<int> max_e_;
    std::vector<std::pair<int, int>> ranges_;
    std::vector<int> orb_to_gas_;
    std::vector<double> weights_;

  private:
    friend class boost::serialization::access;
    template <class Archive>
    void serialize(Archive& ar, const unsigned int) {
      ar & ngas_ & nact_ & nact_elec_ & cumulative_
         & norb_ & min_e_ & max_e_ & ranges_ & orb_to_gas_ & weights_;
    }

    void build_maps();

  public:
    GASSpec() : ngas_(0), nact_(0), nact_elec_(0), cumulative_(true) {}

    GASSpec(const std::vector<int>& norb,
            const std::vector<int>& min_e,
            const std::vector<int>& max_e,
            const int nact_elec,
            const bool cumulative = true,
            const std::vector<double>& weights = {});

    static std::shared_ptr<const GASSpec> from_ptree(
        const std::shared_ptr<const PTree>& idata,
        const int expected_nact,
        const int nact_elec,
        const int nstate);

    static std::vector<double> parse_weights(
        const std::shared_ptr<const PTree>& idata,
        const int nstate);

    int ngas() const { return ngas_; }
    int nact() const { return nact_; }
    int nact_elec() const { return nact_elec_; }
    bool cumulative() const { return cumulative_; }
    bool has_inter_gas_rotations() const { return ngas_ > 1 && nact_ > 1; }

    const std::vector<int>& norb() const { return norb_; }
    const std::vector<int>& min_e() const { return min_e_; }
    const std::vector<int>& max_e() const { return max_e_; }
    const std::vector<std::pair<int, int>>& ranges() const { return ranges_; }
    const std::vector<int>& orb_to_gas() const { return orb_to_gas_; }
    const std::vector<double>& weights() const { return weights_; }

    int gas_of(const int active_orb) const { return orb_to_gas_.at(active_orb); }
    bool same_gas(const int p, const int q) const { return orb_to_gas_.at(p) == orb_to_gas_.at(q); }

    bool allowed(const std::bitset<nbit__>& alpha, const std::bitset<nbit__>& beta) const;
    void print_summary() const;
};

} // namespace bagel

#include <src/util/archive.h>
BOOST_CLASS_EXPORT_KEY(bagel::GASSpec)

#endif
