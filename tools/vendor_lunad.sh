#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunad's tagged release into third_party/lunad (ADR-0031): its headers and its licence, and the tag and the commit in
# VERSION. A copy rather than a fetch, as for LUNOPT (ADR-0030): every build the same without the network.
# Usage: tools/vendor_lunad.sh v0.1.0 [a clone of luna-space/lunad, ../lunad by default]
set -euo pipefail
cd "$(dirname "$0")/.."
tag="${1:?the tag, e.g. v0.1.0}"
repo="${2:-../lunad}"
commit="$(git -C "$repo" rev-parse "${tag}^{commit}")"
rm -rf third_party/lunad
mkdir -p third_party/lunad
git -C "$repo" archive "$tag" include LICENSE | tar -x -C third_party/lunad
printf 'lunad %s, commit %s (github.com/luna-space/lunad), copied by tools/vendor_lunad.sh\n' "$tag" "$commit" \
    > third_party/lunad/VERSION
echo "third_party/lunad: lunad $tag ($commit)"
