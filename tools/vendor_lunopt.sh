#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# LUNOPT's tagged release into third_party/lunopt (ADR-0030): its headers, its licence and notices, and the tag and the
# commit in VERSION. LUNOPT is private until it opens, so lunorbit carries a copy rather than fetching it in every build.
# Usage: tools/vendor_lunopt.sh v0.1.0 [a clone of luna-space/lunopt, ../lunopt by default]
set -euo pipefail
cd "$(dirname "$0")/.."
tag="${1:?the tag, e.g. v0.1.0}"
repo="${2:-../lunopt}"
commit="$(git -C "$repo" rev-parse "${tag}^{commit}")"
rm -rf third_party/lunopt
mkdir -p third_party/lunopt
git -C "$repo" archive "$tag" include LICENSE THIRD_PARTY_NOTICES.md | tar -x -C third_party/lunopt
printf 'LUNOPT %s, commit %s (github.com/luna-space/lunopt), copied by tools/vendor_lunopt.sh\n' "$tag" "$commit" \
    > third_party/lunopt/VERSION
echo "third_party/lunopt: LUNOPT $tag ($commit)"
