# Anonymous cells recovered with a 0.10 Å symmetry tolerance

The 32,000 templates in `precision/symprec.json` derive from the [Alexandria Materials Database](https://alexandria.icams.rub.de/about.html) by Schmidt and collaborators, via the [atom-int-team snapshot](https://huggingface.co/datasets/atom-int-team/alexandria) and [PBE 3D release, 2025-07-02](https://alexandria.icams.rub.de/data/pbe/2025.07.02/). The source material is available under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

This project removed rows reserved for synthetic evaluation, standardized tetragonal, trigonal, hexagonal and orthorhombic cells with spglib, replaced elements with anonymous site classes, rescaled volumes, and sampled geometrically distinct representatives per type. The archive contains no observed diffraction patterns, reference structures from the challenge or competition forecasts.

The SHA-256 of `precision/symprec.json` is `c0fe81199537d2d2c6bbaa818ea4ebc22f9287dc042f545b1f8dfdc3f5f89302`. See [recipe and counts](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/blob/pxrd-retry-20261225/docs/symprec.md) and [public source checksums](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/blob/pxrd-retry-20261225/pxrd/expand/alexandria.sha256).
