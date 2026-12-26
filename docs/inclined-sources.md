# Anonymous monoclinic cells used for PXRD INCLINED

This local supplement contains `precision/inclined.json` (SHA-256 `39a531232a5e0b00664474f0f3ded215cac9452573962d66691b3d216d896a2e`). It contains 13,580 anonymous geometries derived from the public records below. Use the terms and citation requirements of the original data providers. This supplement is for local research replay. No permission to redistribute the source collections is implied.

| Collection | Source | Representative rows | Excluded by donor mask |
|---|---|---:|---:|
| Materials Project | [2023 entries from Matbench Discovery](https://doi.org/10.6084/m9.figshare.22715158) | 81,286 | 723 |
| Materials Project | [atom-int-team snapshot](https://huggingface.co/datasets/atom-int-team/materials-project) | 65,899 | 605 |
| Open Quantum Materials Database | [materials-toolkits snapshot, version 1.8](https://huggingface.co/datasets/materials-toolkits/oqmd) | 627,204 | 4,500 |
| AFLOW | [JARVIS CFID-AFLOW-2](https://doi.org/10.6084/m9.figshare.13215308) | 284,209 | 1,532 |

The project [selected source records](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/blob/pxrd-retry-20261225/docs/expanded-db.md) by compatibility with development input element sets, then removed duplicate geometries and the masked public rows. It selected monoclinic conventional cells in space groups 3 through 15 using spglib at 0.01 Å, normalized their volumes, replaced species with anonymous site labels and retained up to three different geometries in a Wyckoff group. See the [selection protocol and checks](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/blob/pxrd-retry-20261225/docs/inclined.md). No development sample identifiers, observations or evaluation labels are included.
