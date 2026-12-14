//
// BAGEL - Brilliantly Advanced General Electronic Structure Library
// Filename: aim_direct_bridge.h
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

#ifndef __SRC_PROP_AIM_DIRECT_BRIDGE_H
#define __SRC_PROP_AIM_DIRECT_BRIDGE_H

#include <src/prop/aim_h5_export.h>

namespace bagel {
namespace aim_export {

bool aim_direct_is_enabled();

void run_aim_direct_task(
    const std::shared_ptr<const PTree>& itree,
    const std::shared_ptr<const Geometry>& geom,
    const std::shared_ptr<const Reference>& ref);

bool maybe_auto_aim_direct(
    const std::shared_ptr<const Geometry>& geom,
    const std::shared_ptr<const Reference>& ref,
    const std::string& input_stem);

} // namespace aim_export
} // namespace bagel

#endif
