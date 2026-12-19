# Ensemble statistics from rescore_summary.csv: per group of tags and reference, the median, min and max of
# each apoapsis/periapsis metric, over all runs and over the full-arc runs (273 compared apoapses).
# usage: ensemble_stats.py <rescore_summary.csv> <group>=<tag,tag,...> ...
import sys, csv, statistics as st
rows = list(csv.DictReader(open(sys.argv[1])))
def get(tag, ref, ev, k):
    for r in rows:
        if r['tag'] == tag and r['reference'] == ref and r['event'] == ev: return float(r[k])
    return None
mets = [('apo', 'mae_km'), ('apo', 'rmse_km'), ('apo', 'max_abs_km'), ('apo', 'nmae_pct'), ('apo', 'drag_decay_ratio_median'),
        ('apo', 'drag_decay_ratio_total'), ('peri', 'mae_km'), ('peri', 'rmse_km'), ('peri', 'max_abs_km')]
for g in sys.argv[2:]:
    name, tags = g.split('=', 1); tags = tags.split(',')
    for ref in ('original', 'regenerated'):
        full = [t for t in tags if get(t, ref, 'apo', 'n') == 273]
        print(f'== {name} [{ref}] runs {len(tags)}, full-arc {len(full)}: {",".join(full)}')
        for sub, ts in (('all', tags), ('full-arc', full)):
            for ev, k in mets:
                v = [get(t, ref, ev, k) for t in ts]
                if v: print(f'  {sub:8s} {ev:4s} {k:24s} median {st.median(v)!r}  min {min(v)!r}  max {max(v)!r}')
