# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Downloads a week's laser ranges to LAGEOS-1 and -2, the ILRS's solutions beside them and a quarter's ranges to the
Moon's reflectors into oracle/cache/slr (not in version control), each by its checksum:

- the month's normal points (CRD version 2);
- the combined orbits of both satellites (SP3-c, UTC, ITRF) and the combined station solution (SINEX) of the week
  2026-03-08 to 2026-03-14;
- the normal points to the five reflectors on the Moon, January to March 2026 (llr.py).

    python3 -I oracle/slr/fetch.py

The data are the International Laser Ranging Service's, from its EUROLAS Data Center (https://edc.dgfi.tum.de), open;
M. R. Pearlman et al., "The ILRS: approaching 20 years and planning for the future", Journal of Geodesy 93, 2019.
"""

import hashlib
import os
import pathlib
import urllib.request

SERVER = "https://edc.dgfi.tum.de/pub/slr/"
ORBIT = "products/orbits/lageos{0}/260314/ilrsa.orb.lageos{0}.260314.v80.sp3.gz"
POINTS = "data/npt_crd_v2/lageos{0}/2026/lageos{0}_202603.np2"
FILES = {
    POINTS.format(1): "fac6f87550600d01ba27628b3fbbf1a8e834aec52f007314377a703a54db7590",
    POINTS.format(2): "6cc5eeba6e3e0977ef2b643beaa61a2e052b73b54ca0eaefde843f89922ed118",
    ORBIT.format(1): "9dfcb2219a2ed88c831db07bb50f35eb6bf6b7af72a80843943a24294410f88e",
    ORBIT.format(2): "facc27c33e3ee1a139e85c013c0e04882e866ac61d3dad5ad59a0507b26526fa",
    "products/pos+eop/260314/ilrsa.pos+eop.260314.v80.snx.gz":
        "69380df138a1bd9f71807c3b587a71802a18ad3588ffac62c048749ad5bbc5b5",
}  # fmt: skip
MOON = {  # below data/npt_crd_v2
    "apollo11/2026/apollo11_202601.np2": "33758b7e9c087c55710d87d0059ae0cf5c4edb08bc091099e32c953007f2c92c",
    "apollo11/2026/apollo11_202602.np2": "03826191095912b24a0187716e344305e9c0145e641484624e838709c4b226c5",
    "apollo11/2026/apollo11_202603.np2": "d2bed0a429cf07d1293891a1342c9022b2d1e4165f9ce5782a1b6f9266af5609",
    "apollo14/2026/apollo14_202601.np2": "11a909ece91c030fbbd715be1d75529688e60eb3881c32eac2ed532cf6d3428e",
    "apollo14/2026/apollo14_202602.np2": "8387ff08774ea3a91e90c5b3b206e4dbc8d228b18b7a19f0fdd1f931da0d301b",
    "apollo14/2026/apollo14_202603.np2": "ca3606c3865d44eed7b814f2ca50f6f26d09855bbff55b3fdd9d5b024d0b6c7b",
    "apollo15/2026/apollo15_202601.np2": "d534f467894ef763b9bd917564ed2b6f1d8a06f51c139cdd0cab2e7f9111e66f",
    "apollo15/2026/apollo15_202602.np2": "c024495fbaabd8de54b9de8837c4f4f4cff4cc5e6d1737ade68245a00a48b226",
    "apollo15/2026/apollo15_202603.np2": "ed5269975d9caa47488df1bc74b9cd85687231eb0e84e042e33f3d1f359a58f1",
    "luna17/2026/luna17_202601.np2": "b04389fe7cce1b86b0466bc250f3990318e7d4d8ec12dab014d30e85f7ae7d9d",
    "luna17/2026/luna17_202602.np2": "a4e2e2a4259a119d78ca65e3812a44832c3ad1de03d0f3420db41026e6c4534a",
    "luna17/2026/luna17_202603.np2": "11a1fc35a51688fdcb863e7206da8a4875ed40dc5218aa245b339d926ea95b23",
    "luna21/2026/luna21_202601.np2": "68a17f0188ff69209939022704e220ee35f5ec7dc00a691bc7c2ee54bb3b08bf",
    "luna21/2026/luna21_202602.np2": "8fd01916b2d2c81e1ba7f7142a78eefe56774529e2e525bce00caadc66ac82dc",
    "luna21/2026/luna21_202603.np2": "5042b05a90525f199813cd0157c15f08a4a4b04dbd5b5246024a2e462d14baae",
}


def main():
    folder = pathlib.Path(os.path.abspath(__file__)).parent.parent / "cache" / "slr"
    folder.mkdir(parents=True, exist_ok=True)
    for path, checksum in {**FILES, **{"data/npt_crd_v2/" + k: v for k, v in MOON.items()}}.items():
        target = folder / path.rsplit("/", 1)[1]
        if not target.exists():
            request = urllib.request.Request(SERVER + path, headers={"User-Agent": "lunorbit-oracle/1"})
            with urllib.request.urlopen(request, timeout=300) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != checksum:
                raise SystemExit(f"{path}: its checksum is not the one recorded (the publisher may have revised it)")
            target.write_bytes(data)
        print(target.name)


if __name__ == "__main__":
    main()
