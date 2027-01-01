// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// lunorbit base configuration macros (tier K, ADR-0025).

// Marks functions callable from host and CUDA device code.
#ifdef __CUDACC__
#define LUNORBIT_HD __host__ __device__
#else
#define LUNORBIT_HD
#endif
