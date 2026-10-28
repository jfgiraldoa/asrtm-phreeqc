"""MomasEasyPhreeqcRM with a cheaper site re-anchoring (MoMaS 2D; proposal for main).

The repository `_anchor_resident_sites` sends one SURFACE_MODIFY block per cell, each
closed by END, in a single RunString every step. Its cost grows ~quadratically with the
number of chemistry cells (0.014 s for 840 cells, 0.171 s for 3360). Here the same blocks
are sent with a single END (mode "one_end") or in chunks (mode "chunks"); the invariant,
the 1e-8 check and the imposed values are identical. Equality of results is tested in
tests/momas2d_anchor_tests.py.

Provenance: copied from asrtm-phreeqc-public @ a152b91, methods/momas2d/chemistry_fast.py; only the import of
MomasEasyPhreeqcRM now points to asrtm_dg.engines.momas.
"""

from __future__ import annotations

import numpy as np

from asrtm_dg.engines.momas import MomasEasyPhreeqcRM


class FastAnchorMomasPhreeqcRM(MomasEasyPhreeqcRM):
    def __init__(self, *args, anchor_mode="one_end", chunk=500, **kwargs):
        if anchor_mode not in ("repository", "one_end", "chunks"):
            raise ValueError("anchor_mode: repository, one_end or chunks")
        self.anchor_mode, self.chunk = anchor_mode, int(chunk)
        super().__init__(*args, **kwargs)

    def _anchor_blocks(self):
        blocks = []
        for i, material in enumerate(self.materials):
            if material == "inlet":
                continue
            element = "S" if material == "A" else "B"
            factor = self.scale * self.water_volume_l[i]
            sites = factor * self.site_total[i]
            cs1, cs2 = factor * self.snapshot.surface[i]
            blocks.append(f"SURFACE_MODIFY {i}\n -component {element}OH\n"
                          f" -charge_balance 0\n -totals\n {element} {sites:.17g}\n"
                          f" O {sites:.17g}\n H {sites + 3 * cs1 + cs2:.17g}\n"
                          f" [X3] {cs1:.17g}\n [X4] {cs2:.17g}\n")
        return blocks

    def _anchor_resident_sites(self):
        if self.anchor_mode == "repository":
            return super()._anchor_resident_sites()
        error = float(np.max(np.abs(self.snapshot.sites - self.site_total)))
        if error > 1e-8:
            raise RuntimeError(f"Resident site state is already invalid: defect={error:.17g}")
        self.last_site_anchor_correction = error
        blocks = self._anchor_blocks()
        if not blocks:
            return
        if self.anchor_mode == "one_end":
            self._run_string("".join(blocks) + "END\n")
        else:
            for start in range(0, len(blocks), self.chunk):
                self._run_string("END\n".join(blocks[start:start + self.chunk]) + "END\n")
