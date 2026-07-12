"""DEPRECATED shim.

WSSH and the sign-flip indicator are now computed inside ``compute_metrics.py``
(``wssh_from_counties``) on each panel's own county set, using the manuscript's
construction: Spearman rho of concentration on income within each stratum
(minimum 2 counties per stratum), population standard deviation (ddof = 0)
across the available rhos. The earlier standalone implementation in this file
restricted PM2.5 to monitor-source counties and required 3 counties per
stratum, which reproduced neither the manuscript's WSSH means (0.240 / 0.506 /
0.412 / 0.413 for PM2.5 / NO2 / O3 / SO2) nor its sign-flip rates. This shim is
retained so that documented pipeline invocations do not break.
"""
from __future__ import annotations


def main() -> None:
    print("compute_wssh.py is deprecated: WSSH is computed by compute_metrics.py. "
          "Nothing to do.")


if __name__ == "__main__":
    main()
