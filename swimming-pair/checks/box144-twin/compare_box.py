# Compare the 144-wide box twin with the 112-wide extended brighter-pair runs, from their CSVs.
# Usage: python3 compare_box.py <box144-twin dir> <extended-pair dir>
import sys, csv, numpy as np
twin, ref = sys.argv[1], sys.argv[2]
def load(p):
    with open(p) as f:
        r = csv.reader(f); h = next(r); rows = [list(map(float, x)) for x in r if x]
    return {k: np.array(c) for k, c in zip(h, zip(*rows))}
def win(d, key, t0, t1):
    m = (d['t'] >= t0) & (d['t'] <= t1); return d[key][m].mean()
A = load(f"{ref}/lead.csv"); B = load(f"{twin}/lead.csv")
SA = load(f"{ref}/single.csv"); SB = load(f"{twin}/single.csv")
for d in (A, B):
    d['mid'] = (d['X1'] + d['X2']) / 2; d['gap'] = d['X2'] - d['X1']
print("rows", len(A['t']), len(B['t']), "same times:", np.array_equal(A['t'], B['t']))
for T in (2000, 12000, 24000, 32000, 40000, 48000):
    a = win(A, 'mid', T - 60, T) - win(A, 'mid', 400, 460); b = win(B, 'mid', T - 60, T) - win(B, 'mid', 400, 460)
    ga = win(A, 'gap', T - 60, T) - win(A, 'gap', 400, 460); gb = win(B, 'gap', T - 60, T) - win(B, 'gap', 400, 460)
    sa = win(SA, 'X1', T - 60, T) - win(SA, 'X1', 400, 460); sb = win(SB, 'X1', T - 60, T) - win(SB, 'X1', 400, 460)
    la = win(A, 'dalpha_deg', T - 60, T); lb = win(B, 'dalpha_deg', T - 60, T)
    print(f"t={T:>5}: mid 112={a:+.5f} 144={b:+.5f} ({(b/a-1)*100:+.2f}%) | gap 112={ga:+.5f} 144={gb:+.5f} | lone 112={sa:+.6f} 144={sb:+.6f} | lead 112={la:.3f} 144={lb:.3f}")
for name, d in (('112', A), ('144', B)):
    i = np.argmax(d['gap']); print(f"box {name}: max gap {d['gap'][i]:.4f} at t={d['t'][i]:.0f} (+{d['gap'][i]-d['gap'][0]:.4f}); final lead {d['dalpha_deg'][-1]:.3f}")
print("max |mid144-mid112| over run:", np.max(np.abs(B['mid'] - A['mid'])), " max |gap144-gap112|:", np.max(np.abs(B['gap'] - A['gap'])))
T = B['t'][-1]; edges = np.arange(400, T + 1, 200); sg = []
for a0, b0 in zip(edges[:-1], edges[1:]):
    m = (B['t'] >= a0) & (B['t'] <= b0); sg.append(np.sign(np.polyfit(B['t'][m], B['mid'][m], 1)[0]))
sg = np.array(sg); print(f"144 slopes: {int((sg<0).sum())} neg, {int((sg>0).sum())} pos of {len(sg)}")
