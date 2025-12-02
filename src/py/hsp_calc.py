#!/usr/bin/env python3
import itertools
import os

import config
import hsp
import get_infos

def all_possible_blends(solvents: tuple[hsp.Point], step: float) -> hsp.Blend:
        def all_possible_amounts(n: int, total: float) -> tuple:
                if n == 1:
                        yield (total,) if total > 0 else ()
                        return
                for x in [i for i in range(1, total)]:
                        for rest in all_possible_amounts(n - 1, total - x):
                                yield (x,) + rest
        for a in all_possible_amounts(len(solvents), round(100 / step)):
                yield hsp.Blend(solvents, tuple(i * step for i in a))


solvents = tuple(s for s in get_infos.read_solvents(config.SOLVENTS_FILE))
polymers = tuple(p for p in get_infos.read_polymers(config.POLYMERS_FILE))
blend_scores = hsp.Blend_Score_Tree()
header = ""

try:
        output = open(config.RESULTS_FILE, 'w')
except OSError:
        print(f"[ERROR] Failed to create {config.RESULTS_FILE}")

for i in range(1, config.MAX_SOLVENT_AMOUNT + 1):
    for s in itertools.combinations(solvents, i):
        for b in all_possible_blends(s, config.STEP_SIZE):
                reds = [b.calc_RED(p) for p in polymers]
                if all(float(r) <= 1 for r in reds):
                        blend_scores.insert(hsp.Blend_Score(b, sum(reds)))

for i in range(1, config.MAX_SOLVENT_AMOUNT + 1):
        header += f"Solvent {i};%;"

header += "dD;dP;dH\n"
output.write(header)

for bs in blend_scores.traverse():
        output.write(f"{bs.blend.describe(config.MAX_SOLVENT_AMOUNT)}"+config.CSV_SEPARATOR+f"{bs.blend.point.dD}"+config.CSV_SEPARATOR+f"{bs.blend.point.dP}"+config.CSV_SEPARATOR+f"{bs.blend.point.dH}\n")
