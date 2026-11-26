"""Event matching at fixed class/chromosomes; original reciprocal-overlap and breakpoint rules."""
from itertools import combinations
import numpy as np
import pandas as pd
from sv_common import CALLER_ORDER, interval_match

class UnionFind:
    def __init__(self, size: int):
        self.parent = list(range(size))

    def find(self, value: int) -> int:
        while self.parent[value] != value:
            self.parent[value] = self.parent[self.parent[value]]
            value = self.parent[value]
        return value

    def union(self, left: int, right: int) -> None:
        a, b = self.find(left), self.find(right)
        if a != b:
            self.parent[b] = a

def match_metrics(left, right) -> tuple[int, int, float]:
    d1 = abs(int(left.pos1) - int(right.pos1))
    d2 = abs(int(left.pos2) - int(right.pos2))
    reciprocal = np.nan
    if left.chrom1 == left.chrom2 == right.chrom1 == right.chrom2:
        l1 = max(1, int(left.pos2) - int(left.pos1))
        l2 = max(1, int(right.pos2) - int(right.pos1))
        overlap = max(0, min(int(left.pos2), int(right.pos2)) - max(int(left.pos1), int(right.pos1)))
        reciprocal = min(overlap / l1, overlap / l2)
    return d1, d2, reciprocal

def calculate_matches(events: pd.DataFrame, distance_bp: int) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    events = events.reset_index(drop=True).copy()
    uf = UnionFind(len(events))
    rows: list[dict[str, object]] = []
    for (sample, sv_class), subset in events.groupby(["sample", "sv_class"], sort=False):
        caller_groups = {caller: group for caller, group in subset.groupby("caller")}
        for caller_a, caller_b in combinations(CALLER_ORDER, 2):
            if caller_a not in caller_groups or caller_b not in caller_groups:
                continue
            for left in caller_groups[caller_a].itertuples():
                for right in caller_groups[caller_b].itertuples():
                    if not interval_match(left, right, distance_bp):
                        continue
                    uf.union(left.Index, right.Index)
                    d1, d2, reciprocal = match_metrics(left, right)
                    rows.append({
                        "sample": sample, "sv_class": sv_class, "caller_a": caller_a, "caller_b": caller_b,
                        "event_id_a": left.event_id, "event_id_b": right.event_id,
                        "breakpoint1_difference_bp": d1, "breakpoint2_difference_bp": d2,
                        "maximum_breakpoint_difference_bp": max(d1, d2), "reciprocal_overlap": reciprocal,
                        "matching_tolerance_bp": distance_bp,
                    })
    matches = pd.DataFrame(rows, columns=["sample", "sv_class", "caller_a", "caller_b", "event_id_a", "event_id_b", "breakpoint1_difference_bp", "breakpoint2_difference_bp", "maximum_breakpoint_difference_bp", "reciprocal_overlap", "matching_tolerance_bp"])
    components: dict[int, list[int]] = {}
    for index in range(len(events)):
        components.setdefault(uf.find(index), []).append(index)
    cluster_rows, membership_rows = [], []
    for number, indices in enumerate(components.values(), start=1):
        group = events.loc[indices]
        callers = [caller for caller in CALLER_ORDER if caller in set(group.caller)]
        combination = "+".join(callers)
        cluster_id = f"SVCLUSTER_{number:06d}"
        cluster_rows.append({
            "cluster_id": cluster_id, "sample": group.iloc[0]["sample"], "sv_class": group.iloc[0]["sv_class"],
            "caller_combination": combination, "caller_count": len(callers), "record_count": len(group),
            "chrom1": group.iloc[0].chrom1, "min_pos1": int(group.pos1.min()), "max_pos1": int(group.pos1.max()),
            "chrom2": group.iloc[0].chrom2, "min_pos2": int(group.pos2.min()), "max_pos2": int(group.pos2.max()),
        })
        for index in indices:
            membership_rows.append({"cluster_id": cluster_id, "caller": events.loc[index, "caller"], "event_id": events.loc[index, "event_id"]})
    return matches, pd.DataFrame(cluster_rows), pd.DataFrame(membership_rows)
