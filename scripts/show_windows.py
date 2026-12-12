"""Print tests 2 and 3 from window_scan JSON files (summed over files)."""
import json, sys
from collections import defaultdict
tot = defaultdict(lambda: defaultdict(int)); hb = hsb = 0
for p in sys.argv[1:]:
    d = json.load(open(p)); hb += d["human_bases"]; hsb += d["human_specific_bases"]
    for sp, v in d["species"].items():
        t = tot[sp]
        for k in ("windows_used", "sum_a", "sum_b", "flagged"): t[k] += v[k]
        for i in range(3): t[f"all{i}"] += v["all_bases"][i]; t[f"hs{i}"] += v["human_specific"][i]
print(f"files: {len(sys.argv)-1}, human bases: {hb:,}, human-specific (no chimp/gorilla/orangutan base): {hsb:,} ({hsb/hb:.2%})\n")
print("Test 2: 1 kb windows. a = sites human==T!=chimp, b = chimp==T!=human. Flagged = a>=8 and a>=3(b+1).\n")
print("| species | windows | total a | total b | a/b | flagged windows | flagged per 10k windows |")
print("|---|---|---|---|---|---|---|")
for sp, t in tot.items():
    print(f"| {sp} | {t['windows_used']:,} | {t['sum_a']:,} | {t['sum_b']:,} | {t['sum_a']/t['sum_b']:.3f} | {t['flagged']:,} | {t['flagged']/t['windows_used']*1e4:.2f} |")
print("\nTest 3: does human-specific sequence come from T?\n")
print("| species | all human bases: aligned to T | identical | human-specific bases: aligned to T | identical |")
print("|---|---|---|---|---|")
for sp, t in tot.items():
    print(f"| {sp} | {t['all1']/t['all0']:.2%} | {t['all2']/max(t['all1'],1):.2%} | {t['hs1']/max(t['hs0'],1):.2%} | {t['hs2']/max(t['hs1'],1):.2%} |")
