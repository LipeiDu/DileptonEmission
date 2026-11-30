# Licensing

The selected license for Lipei Du's DileptonEmission contributions is **GNU General Public License version 3 or, at your option, any later version** (`GPL-3.0-or-later`). This applies to contributions owned by Lipei Du in the source code, tests, notebooks and documentation. Third-party material retains its existing terms and notices.

Copyright (C) 2026 Lipei Du, for these contributions.

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.

The full license text is in [LICENSE](LICENSE). The README's citation and acknowledgment request describes academic practice and adds no license condition.

## Third-party material and release status

The license choice above covers the rights held by Lipei Du. The following upstream terms still need to be resolved before describing the complete distribution as GPL-3.0-or-later.

| Material | Existing notice or provenance | Status |
| --- | --- | --- |
| Inherited photon-emission interface | Adapted from Chun Shen's [photonEmission_hydroInterface](https://github.com/chunshen1987/photonEmission_hydroInterface), with copyright notices in the source | Confirm permission and GPLv3-compatible terms for the inherited contributions. |
| `src/Hydroinfo_MUSIC.cpp` and `src/Hydroinfo_MUSIC.h` | Björn Schenke's MARTINI reader, marked GNU GPL version 2 | The referenced upstream `COPYING` is absent here. Confirm whether the grant permits later GPL versions, or obtain GPLv3-compatible permission. |
| `src/gauss_quadrature.cpp` | GNU LGPL notices, with attribution to John Burkardt and the original algorithm authors | Preserve those notices and identify the applicable LGPL version and license text from the original distribution. |
| NLO rate implementation and bundled `ph_rates/` tables | NLO code credited to G. Jackson and supplied spectral/running-coupling tables | Confirm the rights holders and redistribution terms for both code and tables. |

The build links GSL, whose installed headers specify GPL version 3 or later. A GPLv2-only grant for the MARTINI reader would be incompatible with this GPLv3-based combination. See the [GSL licensing information](https://www.gnu.org/software/gsl/) and the [GNU version compatibility guidance](https://www.gnu.org/licenses/gpl-faq.html#v2v3Compatibility).

Publication reference data under `notebooks/data/` retain their documented provenance. Confirm the applicable sharing permissions with the data owners when finalizing the release terms.
