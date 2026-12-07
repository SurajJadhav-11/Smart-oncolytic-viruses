"""
Structure checks and first-order PEG reach analysis for the Ad5 fiber-knob MMP-lock study.

INPUT FILES (default locations; run from the repository root: python scripts/peg_reach_analysis.py):
  structures/alphafold3/fold_2026_10_15_15_18_model_0.cif   AlphaFold3 trimer (3 chains, 213 aa each: knob 381-581 + GGGGSPLGLAGC)
  structures/reference/1KAC_Ad12_knob_CARD1.pdb   Ad12 knob (chain A) + CAR D1 (chain B) from the 1KAC crystal structure

WHAT IT DOES
  1. Aligns the Ad12 knob and the Ad5 knob by sequence, then superimposes the Ad5 trimer onto the crystal knob.
  2. Counts knob-CAR residue-pair contacts (<= 5.5 A, heavy atoms: the PRODIGY 'IC' definition), clashes (< 2.0 A) and
     closest approach for: knob core, full extension (uncleaved) and residual GGGGS-PLG (after PLG|LAG cleavage).
  3. Measures where a PEG attached to the C-terminal cysteine (Cys SG) sits relative to the CAR footprint and to the
     other anchors, and compares with the PEG coil size R_F = 0.35 nm * N^(3/5) (N = M / 44.05).
  4. Writes three corrected Ad5-trimer + CAR D1 complexes (chain D = CAR) to structures/complexes/ ; writes results/structure_analysis_results.json and results/Figure_reach.png .
Static single-model geometry only: the extension is low-confidence (flexible), so this is NOT a substitute for MD.
"""
import os, collections
import numpy as np
from scipy.spatial import cKDTree

import sys, json
CIF = sys.argv[1] if len(sys.argv) > 1 else "structures/alphafold3/fold_2026_10_15_15_18_model_0.cif"
WT_PDB = sys.argv[2] if len(sys.argv) > 2 else "structures/reference/1KAC_Ad12_knob_CARD1.pdb"
OUT = sys.argv[3] if len(sys.argv) > 3 else "structures/complexes"
RESULTS = "results"
os.makedirs(OUT, exist_ok=True); os.makedirs(RESULTS, exist_ok=True)
T2O = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K',
       'MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def parse_pdb(fn):
    out = collections.OrderedDict()
    for l in open(fn):
        if l.startswith('ATOM'):
            out.setdefault(l[21], []).append(dict(name=l[12:16].strip(), res=l[17:20].strip(), resi=int(l[22:26]),
                xyz=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]), el=(l[76:78].strip() or l[12:16].strip()[0]), b=float(l[60:66] or 0)))
    return out

def parse_cif(fn):
    lines = open(fn).read().split('\n')
    i = [k for k, l in enumerate(lines) if l.strip() == '_atom_site.group_PDB'][0]
    cols = []; k = i
    while lines[k].startswith('_atom_site.'): cols.append(lines[k].strip().replace('_atom_site.', '')); k += 1
    ix = {c: n for n, c in enumerate(cols)}; out = collections.OrderedDict()
    while k < len(lines) and lines[k].strip() and not lines[k].startswith(('#', 'loop_', '_')):
        r = lines[k].split(); k += 1
        out.setdefault(r[ix['label_asym_id']], []).append(dict(name=r[ix['label_atom_id']], res=r[ix['label_comp_id']], resi=int(r[ix['label_seq_id']]),
            xyz=np.array([float(r[ix['Cartn_x']]), float(r[ix['Cartn_y']]), float(r[ix['Cartn_z']])]), el=r[ix['type_symbol']], b=float(r[ix['B_iso_or_equiv']])))
    return out

def seq_of(atoms):
    d = collections.OrderedDict()
    for a in atoms: d.setdefault(a['resi'], a['res'])
    return [(k, T2O[v]) for k, v in d.items()]

def nw(s1, s2, match=2, mis=-1, gap=-3):
    n, m = len(s1), len(s2); S = np.zeros((n+1, m+1)); T = np.zeros((n+1, m+1), int)
    S[:, 0] = np.arange(n+1)*gap; S[0, :] = np.arange(m+1)*gap; T[1:, 0] = 1; T[0, 1:] = 2
    for i in range(1, n+1):
        for j in range(1, m+1):
            d = S[i-1, j-1] + (match if s1[i-1] == s2[j-1] else mis); u = S[i-1, j] + gap; l = S[i, j-1] + gap
            S[i, j] = max(d, u, l); T[i, j] = 0 if S[i, j] == d else (1 if S[i, j] == u else 2)
    i, j = n, m; pairs = []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and T[i, j] == 0: pairs.append((i-1, j-1)); i -= 1; j -= 1
        elif i > 0 and (j == 0 or T[i, j] == 1): i -= 1
        else: j -= 1
    return pairs[::-1]

def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0); H = (P-Pc).T @ (Q-Qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, Qc - R @ Pc

af = parse_cif(CIF); wt = parse_pdb(WT_PDB)
s12, s5 = seq_of(wt['A']), seq_of(af['A'])
pairs = nw(''.join(x[1] for x in s12), ''.join(x[1] for x in s5[:201]))
ident = sum(s12[i][1] == s5[j][1] for i, j in pairs)
print(f"Ad12 knob vs Ad5 knob: {ident}/{len(pairs)} identical ({100*ident/len(pairs):.0f}%)")
ca12 = {a['resi']: a['xyz'] for a in wt['A'] if a['name'] == 'CA'}; ca5 = {a['resi']: a['xyz'] for a in af['A'] if a['name'] == 'CA'}
idx = [(s12[i][0], s5[j][0]) for i, j in pairs]
P = np.array([ca5[b] for a, b in idx]); Q = np.array([ca12[a] for a, b in idx]); keep = np.ones(len(P), bool)
for _ in range(8):
    R, t = kabsch(P[keep], Q[keep]); d = np.linalg.norm(P@R.T + t - Q, axis=1); keep = d < 2.5
print(f"Superposition: {keep.sum()} core CA pairs, RMSD {np.sqrt((d[keep]**2).mean()):.2f} A")
for c in af:
    for a in af[c]: a['xyz'] = R @ a['xyz'] + t

car = [a for a in wt['B'] if a['el'] != 'H']; ctree = cKDTree(np.array([a['xyz'] for a in car]))
def sel(chain, lo, hi): return [a for a in af[chain] if lo <= a['resi'] <= hi and a['el'] != 'H']
def n_contacts(atoms, cut=5.5):
    s = set()
    for a in atoms:
        for j in ctree.query_ball_point(a['xyz'], cut): s.add((a['resi'], car[j]['resi']))
    return len(s)
def n_clash(atoms): return sum(len(ctree.query_ball_point(a['xyz'], 2.0)) for a in atoms)
def mind(atoms): return min(ctree.query(a['xyz'])[0] for a in atoms)
print("\nknob-CAR D1 contacts (<=5.5 A residue pairs) / clashes (<2 A) / closest approach (A)")
for c in 'ABC':
    core, full, resid = sel(c, 1, 201), sel(c, 202, 213), sel(c, 202, 209)
    print(f" chain {c}: core {n_contacts(core)}/{n_clash(core)}/{mind(core):.1f} | full extension {n_contacts(full)}/{n_clash(full)}/{mind(full):.1f} | residual GGGGS-PLG {n_contacts(resid)}/{n_clash(resid)}/{mind(resid):.1f}")

sg = {c: [a['xyz'] for a in af[c] if a['resi'] == 213 and a['name'] == 'SG'][0] for c in 'ABC'}
A12 = [a for a in wt['A'] if a['el'] != 'H']; t12 = cKDTree(np.array([a['xyz'] for a in A12]))
iface12 = {A12[j]['resi'] for a in car for j in t12.query_ball_point(a['xyz'], 5.5)}
mp = dict(idx); foot = sorted({mp[r] for r in iface12 if r in mp})
print("\nCAR footprint mapped to Ad5 numbering:", [f+380 for f in foot])
print("Anchor (Cys SG) -> nearest CAR atom (A):", {c: round(float(ctree.query(sg[c])[0]), 1) for c in 'ABC'})
foots = [np.array([a['xyz'] for a in af[c] if a['name'] == 'CA' and a['resi'] in foot]) for c in 'ABC']
allf = np.vstack(foots)
print("Anchor -> nearest footprint CA on any chain (A):", {c: round(float(np.linalg.norm(allf - sg[c], axis=1).min()), 1) for c in 'ABC'})
print("Anchor-anchor distances (A):", {k: round(float(np.linalg.norm(sg[k[0]]-sg[k[1]])), 1) for k in ['AB', 'AC', 'BC']})
print("\nPEG coil size (R_F = 0.35 nm * N^0.6):")
for M, nm in [(2000, '2 kDa'), (5000, '5 kDa'), (20000, '20 kDa'), (40000, '40 kDa')]:
    N = M/44.05; print(f"  {nm}: N={N:.0f}, R_F={0.35*N**0.6:.1f} nm")

def write(fn, chains):
    n = 0
    with open(fn, 'w') as f:
        for cid, atoms, off in chains:
            for a in atoms:
                n += 1; nm = a['name'] if len(a['name']) == 4 else ' ' + a['name']
                f.write(f"ATOM  {n:5d} {nm:<4s} {a['res']:3s} {cid}{a['resi']+off:4d}    {a['xyz'][0]:8.3f}{a['xyz'][1]:8.3f}{a['xyz'][2]:8.3f}  1.00{a['b']:6.2f}          {a['el']:>2s}\n")
            f.write("TER\n")
        f.write("END\n")
carall = wt['B']
for tag, hi in [("core_only", 201), ("uncleaved_full_extension", 213), ("residual_GGGGS-PLG", 209)]:
    ch = [(c, [a for a in af[c] if a['resi'] <= hi and a['el'] != 'H' or (a['resi'] <= hi and a['el'] == 'H')], 380) for c in 'ABC']
    ch.append(('D', carall, 0)); write(f"{OUT}/Ad5trimer_CARD1_{tag}.pdb", ch)
print("\nWrote corrected models to ./%s/ (chains A,B,C = Ad5 knob monomers numbered 381-593; chain D = CAR D1)" % OUT)

print("\n--- fraction of the 20 CAR-footprint residues (chain-A copy) within R_F of the Cys anchor ---")
fa = foots[0]
for M,nm in ((2000,'2 kDa'),(5000,'5 kDa'),(20000,'20 kDa')):
    RF = 10*0.35*(M/44.05)**0.6
    dA = np.linalg.norm(fa - sg['A'], axis=1)
    dany = np.min([np.linalg.norm(fa - sg[c], axis=1) for c in 'ABC'], axis=0)
    print(f"{nm}: R_F={RF/10:.1f} nm | anchor on chain A: {int((dA<=RF).sum())}/{len(fa)} = {100*(dA<=RF).mean():.0f}% | any of 3 anchors: {int((dany<=RF).sum())}/{len(fa)} = {100*(dany<=RF).mean():.0f}%")
print("range of chain-A anchor -> footprint residue distances (nm): %.1f-%.1f"%(np.linalg.norm(fa-sg['A'],axis=1).min()/10,np.linalg.norm(fa-sg['A'],axis=1).max()/10))

# ================= consolidated results for the v2 draft =================
import json, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
res = {}
res['align'] = dict(ident=int(ident), n=len(pairs), pct=round(100*ident/len(pairs)), core_pairs=int(keep.sum()), rmsd=float(np.sqrt((d[keep]**2).mean())))
res['contacts'] = {}
for c in 'ABC':
    core, full, resid = sel(c,1,201), sel(c,202,213), sel(c,202,209)
    res['contacts'][c] = dict(core=n_contacts(core), core_clash=int(n_clash(core)), core_min=float(mind(core)),
                              ext=n_contacts(full), ext_clash=int(n_clash(full)), ext_min=float(mind(full)),
                              scar=n_contacts(resid), scar_min=float(mind(resid)))
res['footprint'] = [f+380 for f in foot]
res['sg_to_car_nm'] = {c: float(ctree.query(sg[c])[0]/10) for c in 'ABC'}
res['sg_to_fp_nm'] = {c: float(np.linalg.norm(allf - sg[c], axis=1).min()/10) for c in 'ABC'}
res['sg_spacing_nm'] = [float(np.linalg.norm(sg[a]-sg[b])/10) for a,b in (('A','B'),('A','C'),('B','C'))]
e581 = {c: [a['xyz'] for a in af[c] if a['resi']==201 and a['name']=='CA'][0] for c in 'ABC'}
res['e581_to_car_nm'] = {c: float(ctree.query(e581[c])[0]/10) for c in 'ABC'}
res['e581_spacing_nm'] = [float(np.linalg.norm(e581[a]-e581[b])/10) for a,b in (('A','B'),('A','C'),('B','C'))]
fa = foots[0]; res['fa_n'] = len(fa); res['within'] = {}
RF = {}
for M,nm in ((2000,'2 kDa'),(5000,'5 kDa'),(20000,'20 kDa')):
    RF[nm] = 0.35*(M/44.05)**0.6
    dA = np.linalg.norm(fa - sg['A'], axis=1)/10; dany = np.min([np.linalg.norm(fa - sg[c], axis=1)/10 for c in 'ABC'], axis=0)
    res['within'][nm] = dict(A=int((dA<=RF[nm]).sum()), anyc=int((dany<=RF[nm]).sum()))
res['RF'] = RF
res['dist_range_A_nm'] = [float(np.linalg.norm(fa-sg['A'],axis=1).min()/10), float(np.linalg.norm(fa-sg['A'],axis=1).max()/10)]
bb = {(c,a['resi']): a['b'] for c in af for a in af[c] if a['name']=='CA'}
def st(lo,hi): v=[bb[(c,i)] for c in 'ABC' for i in range(lo,hi+1)]; return dict(mean=float(np.mean(v)),min=float(min(v)),max=float(max(v)))
corev = np.array([bb[(c,i)] for c in 'ABC' for i in range(1,202)])
res['plddt'] = dict(core=st(1,201), core_gt90=float(100*np.mean(corev>90)), core_gt70=float(100*np.mean(corev>70)), rest=st(17,201), tail=st(202,213), linker=st(202,206), motif=st(207,212), cys=st(213,213))
jf = json.load(open(CIF.replace('model_0.cif', 'summary_confidences_0.json'))); res['af3'] = {k: jf[k] for k in ('iptm','ptm','ranking_score','fraction_disordered','has_clash')}
_RAD = {'C':1.70,'N':1.55,'O':1.52,'S':1.80}
_MAX = {'ALA':129,'ARG':274,'ASN':195,'ASP':193,'CYS':167,'GLN':225,'GLU':223,'GLY':104,'HIS':224,'ILE':197,'LEU':201,'LYS':236,'MET':224,'PHE':240,'PRO':159,'SER':155,'THR':172,'TRP':285,'TYR':263,'VAL':174}
def _sphere(n):
    i = np.arange(n) + 0.5; phi = np.arccos(1 - 2*i/n); th = np.pi*(1 + 5**0.5)*i
    return np.c_[np.cos(th)*np.sin(phi), np.sin(th)*np.sin(phi), np.cos(phi)]
_orig = parse_cif(CIF)   # isolated trimer, original AlphaFold coordinates
_at = [(c, a) for c in _orig for a in _orig[c] if a['el'] != 'H']
_X = np.array([a['xyz'] for _, a in _at]); _r = np.array([_RAD.get(a['el'], 1.7) for _, a in _at]) + 1.4; _tr = cKDTree(_X); _pts = _sphere(600); _s = np.zeros(len(_at))
for _i in range(len(_at)):
    _nb = [j for j in _tr.query_ball_point(_X[_i], _r[_i] + _r.max()) if j != _i]; _P = _X[_i] + _pts*_r[_i]; _free = np.ones(len(_pts), bool)
    for j in _nb: _free &= np.linalg.norm(_P - _X[j], axis=1) > _r[j]
    _s[_i] = 4*np.pi*_r[_i]**2*_free.mean()
def _rel(lo, hi):
    v = []
    for ch in 'ABC':
        for ri in range(lo, hi + 1):
            idx = [k for k, (c, a) in enumerate(_at) if c == ch and a['resi'] == ri]; v.append(100*_s[idx].sum()/_MAX[_at[idx[0]][1]['res']])
    return float(np.mean(v))
res['sasa'] = dict(P207_G209=_rel(207, 209), L210_G212=_rel(210, 212), tail_all=_rel(202, 213))
json.dump(res, open(os.path.join(RESULTS,'structure_analysis_results.json'),'w'), indent=1)
# figure
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={'width_ratios':[1.6,1]})
cols = {'A':'#1b9e77','B':'#d95f02','C':'#7570b3'}
for k,c in enumerate('ABC'):
    dd = np.linalg.norm(fa - sg[c], axis=1)/10
    ax[0].scatter(dd, np.full(len(dd), k)+np.random.RandomState(1).uniform(-.12,.12,len(dd)), s=14, color=cols[c])
for nm,v in RF.items(): ax[0].axvline(v, color='k', ls='--', lw=0.9); ax[0].text(v+0.15, 2.55, f"{nm}\nR$_F$={v:.1f} nm", fontsize=7, va='top')
ax[0].set_yticks([0,1,2]); ax[0].set_yticklabels(['A','B','C']); ax[0].set_ylim(-.6,2.8); ax[0].set_xlim(2,15)
ax[0].set_xlabel("Distance, Cys anchor (S) to CAR-footprint residue C$_\\alpha$ (nm)", fontsize=8); ax[0].set_ylabel("Anchor on chain", fontsize=8); ax[0].set_title("A", loc='left', fontweight='bold')
x = np.arange(3); w=.36
ax[1].bar(x-w/2, [100*res['within'][n]['A']/len(fa) for n in RF], w, color='#1b9e77', label='chain-A anchor')
ax[1].bar(x+w/2, [100*res['within'][n]['anyc']/len(fa) for n in RF], w, color='#7570b3', label='any of 3 anchors')
ax[1].set_xticks(x); ax[1].set_xticklabels(list(RF)); ax[1].set_ylabel("Footprint residues within R$_F$ (%)", fontsize=8); ax[1].set_ylim(0,115); ax[1].legend(fontsize=7, loc='upper left'); ax[1].set_title("B", loc='left', fontweight='bold')
for a_ in ax: a_.tick_params(labelsize=8); a_.grid(alpha=.25)
fig.tight_layout(); fig.savefig(os.path.join(RESULTS,'Figure_reach.png'), dpi=400)
print(json.dumps({k:res[k] for k in ('align','contacts','sg_to_car_nm','sg_to_fp_nm','sg_spacing_nm','e581_to_car_nm','e581_spacing_nm','within','RF','dist_range_A_nm','sasa')}, indent=0))
