import argparse
import re
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import matplotlib.colors as mcolors
import meshio
import csv
from collections import defaultdict
import matplotlib.collections as mc
from scipy.spatial import cKDTree
import pandas as pd
import matplotlib.ticker as ticker
from matplotlib.lines import Line2D


parser = argparse.ArgumentParser(description="View the figures for one benchmark output directory.")
parser.add_argument("results", nargs="?", type=Path, default=Path("results_PlasticFatigue_CT"))
BASE = parser.parse_args().results

mpl.rcParams.update({
    'font.family':      'Times New Roman',
    'font.serif':       ['Times New Roman'],
    'mathtext.fontset': 'stix',
    'font.size':        14,
    'figure.dpi':       200,
    'xtick.direction':  'in',
    'ytick.direction':  'in',
})

Y_MID  = 24.0

cmap_d = plt.get_cmap('turbo')

with (BASE / "cycle_summary.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
cycles_csv = np.array([int(row["cycle"]) for row in rows])
delta_a_csv = np.array([float(row["delta_a_mm"]) for row in rows])
if not len(cycles_csv) or np.any(np.diff(cycles_csv) <= 0):
    raise ValueError("Expected strictly increasing CT cycle counts")


def get_da_info(cycle):
    idx = int(np.flatnonzero(cycles_csv == cycle)[0])
    lo, hi = max(idx-1, 0), min(idx+1, len(cycles_csv)-1)
    rate = (delta_a_csv[hi] - delta_a_csv[lo]) / (cycles_csv[hi] - cycles_csv[lo]) if hi > lo else None
    return delta_a_csv[idx], rate


by_cycle = {}
for path in sorted(BASE.glob("result_*cycle*.vtu")):
    match = re.search(r"cycle_?(\d+)$", path.stem)
    if match and int(match[1]) in cycles_csv:
        by_cycle[int(match[1])] = path
if (BASE / "result_final.vtu").is_file():
    by_cycle.setdefault(int(cycles_csv[-1]), BASE / "result_final.vtu")
if not by_cycle:
    raise FileNotFoundError("No CT snapshot matches the cycle history")
target_cycles = [4000, 8000, 12000, 16000]
if not all(n in by_cycle for n in target_cycles):
    available = sorted(by_cycle)
    target_cycles = [available[i] for i in np.linspace(0, len(available)-1, min(4, len(available)), dtype=int)]
snapshots = [{"file": by_cycle[n], "cycle": n, "label": f"(c{i})"}
             for i, n in enumerate(target_cycles, 1)]

pw = 4.0
ph = pw * 24.5 / 50.0

fig, axes = plt.subplots(2, 2,
                         figsize=(pw * 2 + 1.5, ph * 2 + 1.2),
                         gridspec_kw={'hspace': 0.06, 'wspace': 0.04})
fig.patch.set_facecolor('white')

positions = [(0,0), (0,1), (1,0), (1,1)]

for snap, (ri, ci) in zip(snapshots, positions):
    ax = axes[ri, ci]
    m = meshio.read(snap["file"])
    coords = m.points[:, :2]
    tris = m.cells_dict["triangle"]
    mask_up = np.all(coords[tris, 1] >= Y_MID - 1e-10, axis=1)
    triang = mtri.Triangulation(coords[:, 0], coords[:, 1], tris[mask_up])
    d_field = m.point_data["d" if "d" in m.point_data else "s"].ravel()

    ax.tripcolor(triang, d_field,
                 vmin=0, vmax=1, cmap=cmap_d, shading='gouraud')
    ax.set_xlim(0, 50)
    ax.set_ylim(Y_MID, 48.5)
    ax.set_aspect('equal')
    ax.axis('off')

    da, rate = get_da_info(snap['cycle'])

    ax.text(0.03, 0.92, snap['label'],
            transform=ax.transAxes,
            fontsize=16, color='white', ha='left', va='top',
            fontfamily='serif', fontweight='normal')

    info = rf"$N={snap['cycle']},\ \Delta a={da:.3g}$ mm"
    if rate is not None:
        info += "\n" + rf"$\mathrm{{d}}a/\mathrm{{d}}N={rate:.3g}$ mm/cyc"
    ax.text(0.50, 0.85, info,
            transform=ax.transAxes,
            fontsize=15, color='white', ha='center', va='top',
            fontfamily='serif', fontweight='normal', linespacing=1.4)

for ax in axes.flat[len(snapshots):]:
    ax.axis("off")

fig.subplots_adjust(left=0.04, right=0.88, top=0.97, bottom=0.04)

cb_ax = fig.add_axes([0.91, 0.08, 0.025, 0.86])
sm = plt.cm.ScalarMappable(cmap=cmap_d, norm=mcolors.Normalize(0, 1))
sm.set_array([])
cb = fig.colorbar(sm, cax=cb_ax, orientation='vertical')
cb.set_label(r'Damage $d$', fontsize=20, labelpad=8)
cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0])
cb.ax.tick_params(labelsize=18)

plt.show()


mpl.rcParams.update({
    'font.family': 'Times New Roman',
    'font.serif':  ['Times New Roman'],
    'figure.dpi':  200,
    'xtick.direction': 'in',
    'ytick.direction': 'in',
})

msh_path = BASE / 'CT_mesh.msh'
mesh = meshio.read(msh_path)

coords = mesh.points[:, :2]
tris   = mesh.cells_dict['triangle']

tree  = cKDTree(coords)
pairs = tree.query_pairs(r=1e-10)
parent = list(range(len(coords)))

def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x

for a, b in pairs:
    ra, rb = find(a), find(b)
    if ra != rb: parent[ra] = rb

remap           = np.array([find(i) for i in range(len(coords))])
unique_ids, inv = np.unique(remap, return_inverse=True)
merged_coords   = coords[unique_ids]
merged_tris     = inv[tris].astype(int)

edge_count = {}
for tri in merged_tris:
    for i in range(3):
        a, b = tri[i], tri[(i+1)%3]
        key  = (min(a,b), max(a,b))
        edge_count[key] = edge_count.get(key, 0) + 1

bdy_edges = {e for e, cnt in edge_count.items() if cnt == 1}
adj = defaultdict(list)
for a, b in bdy_edges:
    adj[a].append(b); adj[b].append(a)

visited, loops = set(), []
for start in adj:
    if start in visited: continue
    chain = [start]; visited.add(start); cur = start
    while True:
        nxt = [n for n in adj[cur] if n not in visited]
        if not nxt: break
        nxt = nxt[0]; visited.add(nxt); chain.append(nxt); cur = nxt
    if len(chain) > 1:
        loops.append(np.array([merged_coords[n] for n in chain]))

def poly_area(pts):
    x, y = pts[:,0], pts[:,1]
    return 0.5 * abs(np.dot(x, np.roll(y,-1)) - np.dot(y, np.roll(x,-1)))

outer_idx = int(np.argmax([poly_area(lp) for lp in loops]))

xmin, ymin = coords.min(axis=0)
xmax, ymax = coords.max(axis=0)
padx = 0.03*(xmax-xmin)
pady = 0.03*(ymax-ymin)

fig, ax = plt.subplots(figsize=(6.0, 5.8))
fig.patch.set_facecolor('white')
ax.set_facecolor('white')

ax.add_collection(mc.PolyCollection(
    coords[tris], facecolor='#B8D4E8', edgecolor='none', zorder=1))

ax.triplot(coords[:,0], coords[:,1], tris,
           color='#5A8FAA', linewidth=0.20, zorder=2)

for i, loop in enumerate(loops):
    closed = np.vstack([loop, loop[0]])
    lw = 2.2 if i == outer_idx else 1.2
    ax.plot(closed[:,0], closed[:,1],
            color='black', linewidth=lw,
            solid_capstyle='round', solid_joinstyle='round', zorder=3)

ax.set_xlim(xmin - padx, xmax + padx)
ax.set_ylim(ymin - pady, ymax + pady)
ax.set_aspect('equal')
ax.axis('off')

plt.tight_layout(pad=0.3)
plt.show()


mpl.rcParams.update({
    'font.family':        'Times New Roman',
    'font.serif':         ['Times New Roman'],
    'mathtext.fontset':   'stix',
    'font.size':          20,
    'axes.linewidth':     2.2,
    'xtick.major.width':  2.0,
    'ytick.major.width':  2.0,
    'xtick.minor.width':  1.2,
    'ytick.minor.width':  1.2,
    'xtick.major.size':   5.5,
    'ytick.major.size':   5.5,
    'xtick.minor.size':   3.0,
    'ytick.minor.size':   3.0,
    'xtick.direction':    'in',
    'ytick.direction':    'in',
    'xtick.top':          True,
    'ytick.right':        True,
})

def reference_data(name):
    path = BASE / name
    columns = ["N", "delta_a"]
    return pd.read_csv(path, header=None, names=columns) if path.is_file() else pd.DataFrame(columns=columns)


df_sim = pd.DataFrame({"N": cycles_csv, "delta_a": delta_a_csv})
df_exp = reference_data("experiment.csv")
df_xie = reference_data("Xie_CT.csv")


def sampled_points(df, n=12):
    idx = np.linspace(0, len(df)-1, min(n, len(df)), dtype=int)
    return df.iloc[np.unique(idx)]

exp_pts = df_exp.copy()
xie_pts = sampled_points(df_xie, n=30)

sim_color = '#1B6CA8'
exp_color = '#2f2f2f'
xie_color = '#D4700A'

fig, ax = plt.subplots(figsize=(9.5, 5.8))
fig.patch.set_facecolor('white')
fig.subplots_adjust(left=0.12, right=0.97, top=0.96, bottom=0.15)

ax.plot(df_sim['N'], df_sim['delta_a'],
        color=sim_color, linewidth=3.4,
        solid_capstyle='round', solid_joinstyle='round', zorder=4)
ax.plot(df_xie['N'], df_xie['delta_a'],
        color=xie_color, linewidth=2.8,
        linestyle='-.', dashes=(6.0, 2.0, 1.4, 2.0),
        solid_capstyle='round', solid_joinstyle='round', zorder=3)

ax.plot(exp_pts['N'], exp_pts['delta_a'],
        linestyle='None', marker='s', markersize=9.0,
        markerfacecolor='white', markeredgecolor=exp_color,
        markeredgewidth=1.5, zorder=5)
ax.plot(xie_pts['N'], xie_pts['delta_a'],
        linestyle='None', marker='^', markersize=5.5,
        markerfacecolor='white', markeredgecolor=xie_color,
        markeredgewidth=1.3, zorder=4)

for cycle, marker in zip(target_cycles, ("o", "D", "^", "s")):
    da, _ = get_da_info(cycle)
    ax.plot(cycle, da, linestyle="None", marker=marker, markersize=8.0,
            markerfacecolor=sim_color, markeredgecolor="white",
            markeredgewidth=1.2, zorder=6)

ax.set_xlabel(r'Cycle number $N$', fontsize=22, labelpad=4)
ax.set_ylabel(r'Crack extension $\Delta a$ (mm)', fontsize=22, labelpad=4)
ax.grid(which='major', linestyle='--', linewidth=0.55,
        color='#d0d0d0', alpha=0.85, zorder=0)
ax.xaxis.set_minor_locator(ticker.AutoMinorLocator(5))
ax.yaxis.set_minor_locator(ticker.AutoMinorLocator(5))
ax.tick_params(axis='both', which='major', labelsize=20, pad=4)
ax.set_xlim(left=0)
ax.set_ylim(bottom=0)

formatter = ticker.ScalarFormatter(useMathText=True)
formatter.set_scientific(True)
formatter.set_powerlimits((4, 4))
ax.xaxis.set_major_formatter(formatter)

legend_handles = [
    Line2D([0],[0], color=sim_color, linewidth=3.4,
           marker='o', markersize=7, markerfacecolor=sim_color,
           markeredgecolor='white', markeredgewidth=1.2,
           label='Present work'),
    Line2D([0],[0], color=exp_color, linewidth=0,
           marker='s', markersize=9.0,
           markerfacecolor='white', markeredgecolor=exp_color,
           markeredgewidth=1.5, label='Experiment'),
    Line2D([0],[0], color=xie_color, linewidth=2.8,
           linestyle='-.', dashes=(6.0, 2.0, 1.4, 2.0),
           marker='^', markersize=5.5,
           markerfacecolor='white', markeredgecolor=xie_color,
           markeredgewidth=1.3, label='Xie et al.'),
]

if df_xie.empty:
    legend_handles.pop(2)
if df_exp.empty:
    legend_handles.pop(1)
ax.legend(handles=legend_handles, fontsize=22, frameon=False,
          loc='upper left', handlelength=3.2,
          labelspacing=0.38, handletextpad=0.7, borderpad=0.2)

plt.show()
