#!/usr/bin/env python3
"""
Inversion script for the SCS_example field data (FMT2D)
======================================================
Inputs (SCS_example/, supplied by the user, never modified):
  - init_vp.smesh        Initial Vp model (1051 x 234, dx=0.3 km, dz=0.15 km,
                         34.95 km below seafloor)
  - init_moho.dat        Moho interface (1051 points, aligned with the grid
                         columns, z=11~19 km)
  - init_sed_bottom.dat  Base of sediments (1051 points, z=1.06~6.98 km)
  - geom_pg+pmp+pn.dat   Observed traveltimes (22 OBS sources, phase 1=Pg/Pn
                         11662 picks, phase 3=PmP 5312 picks)
  - invert2d.in          Inversion parameters (copied verbatim into the working
                         directory, not modified)

Workflow:
  1. Create the working directory SCS_example/inversion and copy the
     model/interface/data files and invert2d.in
  2. Write frechet.in (velocity grid 1 + Moho interface 4; no PsedP data,
     base of sediments fixed)
  3. Run bin/invert2d (through WSL)
  4. Run the fmt2d forward modelling with the final inverted model
     (to output ray paths)
  5. Plot: velocity model, velocity perturbation, Moho change, ray density,
     RMS convergence, residual histograms, ray paths
"""

import os
import re
import shutil
import subprocess
import sys
import colorsys

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

# ============================================================
# Path configuration
# ============================================================
ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, 'SCS_example')
WORK_DIR = os.path.join(DATA_DIR, 'inversion')
BIN_DIR = os.path.join(ROOT, 'bin')
FMT2D_EXE = os.path.join(BIN_DIR, 'fmt2d')
INVERT2D_EXE = os.path.join(BIN_DIR, 'invert2d')

SMEsh = 'init_vp.smesh'
MOHO = 'init_moho.dat'
SED = 'init_sed_bottom.dat'
GEOM = 'geom_pg+pmp+pn.dat'

PALETTE_DIR = os.path.join(DATA_DIR, 'palettes')
VELOCITY_CPT = os.path.join(PALETTE_DIR, 'velocity.cpt')   # velocity palette (1.6~8.5 km/s)
DWS_CPT = os.path.join(PALETTE_DIR, 'dws.cpt')             # ray-density palette (0~2000)

ZMAX_PLOT = 25.0      # lower plot limit in depth (deepest Moho is 19 km)
VMIN, VMAX = 1.8, 8.2  # velocity colour-bar range


# ============================================================
# WSL helpers
# ============================================================
def win_to_wsl_path(win_path):
    win_path = win_path.replace('\\', '/')
    if len(win_path) >= 2 and win_path[1] == ':':
        return f'/mnt/{win_path[0].lower()}{win_path[2:]}'
    return win_path


def run_in_wsl(exe_path, cwd, timeout=3600):
    wsl_exe = win_to_wsl_path(exe_path)
    wsl_cwd = win_to_wsl_path(cwd)
    if os.name == 'nt':
        cmd = ['wsl', '-e', 'bash', '-c', f'cd {wsl_cwd} && {wsl_exe}']
    else:
        cmd = ['bash', '-c', f'cd {wsl_cwd} && {wsl_exe}']
    print(f'  Running: {wsl_exe} (cwd {wsl_cwd}, timeout {timeout}s)', flush=True)
    return subprocess.run(cmd, capture_output=True, timeout=timeout,
                          encoding='utf-8', errors='replace')


# ============================================================
# Input readers
# ============================================================
def read_smesh(filename):
    """Read an smesh file; vel has shape (nz, nx)"""
    with open(filename, 'r') as f:
        tokens = f.read().split()
    nx, nz = int(tokens[0]), int(tokens[1])
    vwater, vair = float(tokens[2]), float(tokens[3])
    x = np.array([float(tokens[4 + i]) for i in range(nx)])
    topo = np.array([float(tokens[4 + nx + i]) for i in range(nx)])
    z_rel = np.array([float(tokens[4 + 2 * nx + i]) for i in range(nz)])
    vel = np.zeros((nz, nx))
    base = 4 + 2 * nx + nz
    for ix in range(nx):
        vel[:, ix] = np.array([float(v) for v in
                               tokens[base + ix * nz: base + (ix + 1) * nz]])
    return nx, nz, vwater, x, topo, z_rel, vel


def read_interface(filename):
    data = np.loadtxt(filename)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return data[:, 0], data[:, 1]


def read_ttimes(filename):
    """Read the geom file (S lines = sources, R lines = receivers)"""
    sources, receivers = [], []
    with open(filename, 'r') as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    nsrc = int(lines[0])
    k = 1
    for sid in range(1, nsrc + 1):
        parts = lines[k].split()
        sx, sz, nrec = float(parts[1]), float(parts[2]), int(parts[3])
        sources.append({'id': sid, 'x': sx, 'z': sz, 'nrec': nrec})
        k += 1
        for _ in range(nrec):
            rp = lines[k].split()
            receivers.append({'src_id': sid, 'x': float(rp[1]), 'z': float(rp[2]),
                              'phase': int(rp[3]), 't_obs': float(rp[4]),
                              'unc': float(rp[5])})
            k += 1
    return sources, receivers


def read_residuals(fname):
    residuals, phases = [], []
    with open(fname, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) >= 7:
                phases.append(int(parts[3]))
                residuals.append(float(parts[6]))
    return np.array(residuals), np.array(phases)


def read_ray_density(fname):
    with open(fname, 'r') as f:
        tokens = f.read().split()
    rd_nx, rd_nz = int(tokens[0]), int(tokens[1])
    rd_x = np.array([float(tokens[2 + i]) for i in range(rd_nx)])
    rd_z = np.array([float(tokens[2 + rd_nx + i]) for i in range(rd_nz)])
    ray_density = np.zeros((rd_nz, rd_nx))
    idx = 2 + rd_nx + rd_nz
    while idx + 2 < len(tokens):
        ix, iz, cnt = int(tokens[idx]), int(tokens[idx + 1]), float(tokens[idx + 2])
        if 1 <= ix <= rd_nx and 1 <= iz <= rd_nz:
            ray_density[iz - 1, ix - 1] = cnt
        idx += 3
    return rd_x, rd_z, ray_density


def read_rays(fname):
    rays, info = [], []
    with open(fname, 'r') as f:
        while True:
            header = f.readline()
            if not header:
                break
            header = header.strip()
            if not header or not header.startswith('>'):
                continue
            parts = header[1:].split()
            if len(parts) < 4:
                continue
            try:
                src_id, rcv_id = int(parts[0]), int(parts[1])
                phase_id, travel_time = int(parts[2]), float(parts[3])
            except (ValueError, IndexError):
                continue
            ray_path = []
            while True:
                pos = f.tell()
                line = f.readline()
                if not line:
                    break
                ls = line.strip()
                if ls.startswith('>'):
                    f.seek(pos)
                    break
                if not ls:
                    continue
                vals = ls.split()
                if len(vals) >= 2:
                    try:
                        ray_path.append((float(vals[0]), float(vals[1])))
                    except ValueError:
                        f.seek(pos)
                        break
            if ray_path:
                rays.append(np.array(ray_path))
                info.append((src_id, rcv_id, phase_id, travel_time))
    return rays, info


# ============================================================
# Input file writers
# ============================================================
def write_refl(filename, x, z):
    with open(filename, 'w') as f:
        for xi, zi in zip(x, z):
            f.write(f'{xi:12.3f} {zi:12.3f}\n')


def write_fmt2d_in(filename, smesh, refl, sed, geom, write_rays=True,
                   arrivals='arrivals.dat', obs='obs_times.dat',
                   rays_prefix='rays_src'):
    with open(filename, 'w') as f:
        f.write(f'{smesh}\n{refl}\n{sed}\n{geom}\n')
        f.write(f'{"T" if write_rays else "F"}\n')
        f.write(f'{arrivals}\n{obs}\n{rays_prefix}\n')


def write_frechet_in(filename, invert_ifaces=(4,)):
    """frechet.in: velocity grid 1 (Vp) is inverted; interfaces are given by
    invert_ifaces.

    Interface numbering: 1=sea surface 2=seafloor 3=base of sediments
    4=Moho 5=model bottom
    This dataset contains only Pg/Pn and PmP (no PsedP), so the base of sediments is
    not directly constrained and is therefore kept fixed at its initial depth.
    """
    with open(filename, 'w') as f:
        f.write('1\n')            # do_frechet
        f.write('1\n')            # n_inv_vgrid
        f.write('1\n')            # vgrid index
        f.write('1\n')            # vtype = 1 (Vp)
        f.write(f'{len(invert_ifaces)}\n')
        for iif in invert_ifaces:
            f.write(f'{iif}\n')


def prepare_workdir():
    print('\n[1] Preparing working directory...')
    if os.path.exists(WORK_DIR):
        shutil.rmtree(WORK_DIR)
    os.makedirs(WORK_DIR)

    # Copy the model/interface/data/parameter files verbatim
    for name in (SMEsh, MOHO, SED, GEOM, 'invert2d.in'):
        src = os.path.join(DATA_DIR, name)
        if not os.path.exists(src):
            raise FileNotFoundError(f'Missing input file: {src}')
        shutil.copyfile(src, os.path.join(WORK_DIR, name))
    print(f'  Copied: {SMEsh}, {MOHO}, {SED}, {GEOM}, invert2d.in')

    # Interface nodes must map one-to-one onto the propagation grid columns
    # (otherwise the PmP time field is corrupted)
    nx, nz, _, xpos, _, _, _ = read_smesh(os.path.join(WORK_DIR, SMEsh))
    for name in (MOHO, SED):
        ix, iz = read_interface(os.path.join(WORK_DIR, name))
        err = np.max(np.abs(ix - xpos)) if len(ix) == len(xpos) else np.inf
        if err > 1e-6:
            zi = np.interp(xpos, ix, iz)
            write_refl(os.path.join(WORK_DIR, name), xpos, zi)
            print(f'  {name}: resampled {len(ix)} -> {len(xpos)} points '
                  f'(grid column alignment)')
        else:
            print(f'  {name}: {len(ix)} points, already aligned with the grid '
                  f'columns (error {err:.2e} km)')

    write_frechet_in(os.path.join(WORK_DIR, 'frechet.in'), invert_ifaces=(4,))
    print('  frechet.in: invert velocity grid 1 + interface 4 (Moho); '
          'interface 3 (base of sediments) fixed')

    with open(os.path.join(WORK_DIR, 'invert2d.in')) as f:
        print('\n  invert2d.in (user parameters, unmodified):')
        for i, line in enumerate(f, 1):
            print(f'    {i:2d}: {line.rstrip()}')


# ============================================================
# Execution
# ============================================================
def run_inversion():
    print('\n[2] Running the invert2d inversion...', flush=True)
    result = run_in_wsl(INVERT2D_EXE, WORK_DIR, timeout=28800)
    with open(os.path.join(WORK_DIR, 'invert_stdout.log'), 'w',
              encoding='utf-8') as f:
        f.write(result.stdout or '')
        f.write('\n--- STDERR ---\n')
        f.write(result.stderr or '')
    if result.returncode != 0:
        print('  Error: inversion failed!')
        print('  STDOUT:', (result.stdout or '')[-3000:])
        print('  STDERR:', (result.stderr or '')[-1500:])
        raise RuntimeError('invert2d failed')
    print('  Inversion finished')


def run_final_forward():
    """Run one forward pass with the final inverted model to output ray paths"""
    inv_smesh = os.path.join(WORK_DIR, 'vgrid_1_vtype1.smesh')
    inv_moho = os.path.join(WORK_DIR, 'iface_4.refl')
    if not (os.path.exists(inv_smesh) and os.path.exists(inv_moho)):
        print('  Warning: inverted model or Moho file missing, '
              'skipping the ray-path forward run')
        return False
    shutil.copyfile(inv_smesh, os.path.join(WORK_DIR, 'final_vp.smesh'))
    write_fmt2d_in(os.path.join(WORK_DIR, 'fmt2d.in'),
                   smesh='final_vp.smesh', refl='iface_4.refl', sed=SED,
                   geom=GEOM, write_rays=True,
                   arrivals='final_arrivals.dat', obs='final_obs_times.dat',
                   rays_prefix='final_rays_src')
    print('\n[3] Forward modelling with the final model (ray-path output)...',
          flush=True)
    result = run_in_wsl(FMT2D_EXE, WORK_DIR, timeout=7200)
    if result.returncode != 0:
        print('  Warning: forward modelling failed, skipping the ray-path figure')
        print('  STDOUT:', (result.stdout or '')[-2000:])
        return False
    with open(os.path.join(WORK_DIR, 'fmt2d_stdout.log'), 'w',
              encoding='utf-8') as f:
        f.write(result.stdout or '')
        f.write('\n--- STDERR ---\n')
        f.write(result.stderr or '')
    print('  Forward modelling finished')
    return True


# ============================================================
# Plotting
# ============================================================
def build_vel_grid(x_smesh, topo, z_rel, vel, nz_grid=400, nx_grid=None):
    """Interpolate onto a regular (absolute depth) grid;
    returns x_grid, z_grid, vel_grid(nz,nx)"""
    if nx_grid is None:
        nx_grid = max(len(x_smesh), 800)
    x_fine = np.linspace(x_smesh.min(), x_smesh.max(), nx_grid)
    topo_fine = np.interp(x_fine, x_smesh, topo)
    vel_xfine = np.zeros((len(z_rel), nx_grid))
    for iz in range(len(z_rel)):
        vel_xfine[iz, :] = np.interp(x_fine, x_smesh, vel[iz, :])
    z_max = topo_fine.max() + z_rel.max()
    z_grid = np.linspace(0, z_max, nz_grid)
    vel_grid = np.full((nz_grid, nx_grid), np.nan)
    for ix in range(nx_grid):
        z_r_col = z_grid - topo_fine[ix]
        ok = (z_r_col >= 0) & (z_r_col <= z_rel[-1])
        if np.any(ok):
            vel_grid[ok, ix] = np.interp(z_r_col[ok], z_rel, vel_xfine[:, ix])
    return x_fine, z_grid, vel_grid


def build_ray_mask(x_grid, z_grid, rd_x, rd_z, ray_density, topo=None):
    nz_grid, nx_grid = len(z_grid), len(x_grid)
    mask = np.zeros((nz_grid, nx_grid), dtype=bool)
    for ix in range(nx_grid):
        x = x_grid[ix]
        if x < rd_x.min() or x > rd_x.max():
            continue
        rd_col = np.array([np.interp(x, rd_x, ray_density[iz_rd, :],
                                     left=0, right=0)
                           for iz_rd in range(len(rd_z))])
        z = z_grid
        if topo is not None:
            z = np.where(z < topo[ix], np.nan, z)
        okz = ~np.isnan(z) & (z >= rd_z.min()) & (z <= rd_z.max())
        if np.any(okz):
            vals = np.interp(z[okz], rd_z, rd_col, left=0, right=0)
            mask[okz, ix] = vals > 0
    return smooth_mask(mask)


def smooth_mask(mask, sigma=(7, 4)):
    """Smooth the ray-coverage boundary to remove the staircase edges of the
    0.3 km grid

    Array shape (nz, nx): sigma=(7, 4) corresponds to a transition zone of about
    0.8 km vertically and 1.6 km laterally.
    """
    return gaussian_filter(mask.astype(float), sigma=sigma) >= 0.5


# ============================================================
# GMT cpt palettes
# ============================================================
def _parse_cpt_color(token, model):
    vals = [float(v) for v in re.split(r'[-/]', token)]
    if model == 'hsv':
        h, s, v = vals
        return colorsys.hsv_to_rgb((h % 360.0) / 360.0, s, v)
    return tuple(np.clip(c / 255.0, 0.0, 1.0) for c in vals)


def read_cpt(path):
    """Read a GMT cpt palette; returns (zmin, zmax, [(z, (r,g,b)), ...])"""
    model = 'rgb'
    pts = []
    with open(path, 'r') as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                if 'HSV' in s.upper():
                    model = 'hsv'
                continue
            parts = s.split()
            if parts[0] in ('B', 'F', 'N', 'A'):
                continue
            z1, c1, z2, c2 = float(parts[0]), parts[1], float(parts[2]), parts[3]
            pts.append((z1, _parse_cpt_color(c1, model)))
            pts.append((z2, _parse_cpt_color(c2, model)))
    pts.sort(key=lambda p: p[0])
    return pts[0][0], pts[-1][0], pts


def smooth_colormap(base, sigma=6.0, n=512, name='smooth'):
    """Smooth along the colour ramp to remove the hard breaks that segmented
    palettes such as RdBu_r show on a colour bar"""
    cols = base(np.linspace(0.0, 1.0, n))[:, :3]
    cols = gaussian_filter1d(cols, sigma=sigma, axis=0, mode='nearest')
    cmap = mcolors.LinearSegmentedColormap.from_list(name, cols)
    cmap.set_bad('white')
    return cmap


def make_velocity_cmap():
    """Map velocity.cpt onto [VMIN, VMAX]
    (cropped to the actual 1.6~8.5 km/s colour segment)"""
    z0, z1, _ = read_cpt(VELOCITY_CPT)
    frac = ((VMIN - z0) / (z1 - z0), (VMAX - z0) / (z1 - z0))
    return cpt_colormap(VELOCITY_CPT, VMIN, VMAX, name='velocity', frac=frac)


def cpt_colormap(path, vmin, vmax, name='cpt', frac=(0.0, 1.0)):
    """Map a cpt palette onto [vmin, vmax]

    frac selects which part of the palette (0~1) is used, avoiding palette ends
    whose colours are unsuitable for this figure.
    """
    z0, z1, pts = read_cpt(path)
    zs = np.array([p[0] for p in pts])
    cs = np.array([p[1] for p in pts], dtype=float)
    lo = z0 + frac[0] * (z1 - z0)
    hi = z0 + frac[1] * (z1 - z0)
    t = np.linspace(0.0, 1.0, 256)
    zz = lo + t * (hi - lo)
    cols = np.column_stack([np.interp(zz, zs, cs[:, k]) for k in range(3)])
    cmap = mcolors.LinearSegmentedColormap.from_list(name, list(zip(t, cols)))
    cmap.set_bad('white')
    return cmap


def plot_velocity_model(ax, x_smesh, topo, z_rel, vel, title,
                        interfaces=None, sources=None, ray_mask=None,
                        contour_levels=None, label_levels=None,
                        contour_fmt='%.1f', cmap=None):
    x_grid, z_grid, vel_grid = build_vel_grid(x_smesh, topo, z_rel, vel)
    mask = np.isnan(vel_grid)
    if ray_mask is not None:
        mask = mask | (~ray_mask)
    vel_plot = np.ma.array(np.where(np.isnan(vel_grid), VMIN, vel_grid),
                           mask=mask)
    if cmap is None:
        cmap = plt.cm.jet_r.copy()
    cmap.set_bad('white')
    im = ax.pcolormesh(x_grid, z_grid, vel_plot, cmap=cmap,
                       vmin=VMIN, vmax=VMAX, shading='auto')
    if contour_levels is not None:
        # White halo plus thin black lines keeps the contours legible on both
        # light and dark backgrounds
        ax.contour(x_grid, z_grid, vel_plot, levels=contour_levels,
                   colors='white', linewidths=1.3, alpha=0.55, zorder=2.4)
        ax.contour(x_grid, z_grid, vel_plot, levels=contour_levels,
                   colors='k', linewidths=0.4, alpha=0.85, zorder=2.5)
        if label_levels is not None:
            cs_lab = ax.contour(x_grid, z_grid, vel_plot,
                                levels=label_levels, colors='none',
                                zorder=2.5)
            clabels = ax.clabel(cs_lab, inline=True, fontsize=7,
                                fmt=contour_fmt, colors='k')
            for t in clabels:
                t.set_bbox(dict(facecolor='white', alpha=0.85,
                                edgecolor='none', pad=0.6))
    ax.fill_between(x_smesh, 0, topo, color='white', zorder=1)
    ax.plot(x_smesh, topo, 'k-', linewidth=1.2, zorder=3, label='Seafloor')
    if interfaces:
        for ifx, ifz, style, color, label, lw in interfaces:
            ax.plot(ifx, ifz, linestyle=style, color=color,
                    linewidth=lw, label=label, zorder=3.5)
    if sources is not None:
        for sx, sz in sources:
            ax.plot(sx, sz, 'v', color='magenta', markersize=6,
                    markeredgecolor='k', markeredgewidth=0.4, zorder=5)
    ax.set_xlabel('Distance (km)')
    ax.set_ylabel('Depth (km)')
    ax.set_title(title)
    ax.set_xlim(x_smesh.min(), x_smesh.max())
    ax.set_ylim(ZMAX_PLOT, 0)
    return im


def read_rms_series(log_file):
    """Parse the per-iteration RMS and RMS_new values from the invert2d log"""
    iters, rms_vals, rms_new_vals = [], [], []
    try:
        with open(log_file, 'r') as f:
            for line in f:
                if not line.strip().startswith('Iteration'):
                    continue
                try:
                    idx_rms = line.index('RMS=')
                    idx_rms_new = line.index('RMS_new=')
                    rms = float(line[idx_rms + 4:idx_rms_new].strip().split()[0])
                    rms_new = float(line[idx_rms_new + 8:].strip().split()[0])
                    iters.append(int(line.split()[1]))
                    rms_vals.append(rms)
                    rms_new_vals.append(rms_new)
                except (ValueError, IndexError):
                    continue
    except FileNotFoundError:
        return [], [], []
    return iters, rms_vals, rms_new_vals


def plot_rms_convergence(log_file, filename):
    iters, rms_vals, rms_new_vals = read_rms_series(log_file)
    if not iters:
        print(f'  Warning: no RMS data found in the log {log_file}')
        return
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(iters, rms_vals, 'bo-', markersize=5, linewidth=1.5, label='RMS')
    ax.plot(iters, rms_new_vals, 'rs--', markersize=5, linewidth=1.5,
            label='RMS (new model)')
    ax.set_xlabel('Iteration')
    ax.set_ylabel('RMS (s)')
    ax.set_title('RMS Convergence (SCS_example)')
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    plt.savefig(filename, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved {filename}')


def plot_residual_histograms(res_init_file, res_final_file, filename):
    res_i, ph_i = read_residuals(res_init_file)
    res_f, ph_f = read_residuals(res_final_file)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    all_res = np.concatenate([res_i, res_f])
    bins = np.linspace(all_res.min() - 0.02, all_res.max() + 0.02, 61)
    for ax, res, ph, ttl in [(axes[0], res_i, ph_i, 'Initial'),
                             (axes[1], res_f, ph_f, 'Final')]:
        for pid, lbl, c in [(1, 'Pg/Pn', 'tab:blue'), (3, 'PmP', 'tab:red')]:
            sel = res[ph == pid]
            if len(sel):
                ax.hist(sel, bins=bins, alpha=0.6, color=c,
                        label=f'{lbl} (n={len(sel)}, RMS={np.sqrt(np.mean(sel**2))*1000:.1f} ms)',
                        edgecolor='black', linewidth=0.3)
        ax.axvline(0, color='k', linestyle='--', linewidth=1)
        rms_all = np.sqrt(np.mean(res ** 2)) * 1000
        ax.set_title(f'{ttl} Residuals (RMS={rms_all:.1f} ms)', fontsize=11)
        ax.set_xlabel('Residual (s)')
        ax.set_ylabel('Count')
        ax.legend(fontsize=8)
    fig.suptitle('Travel Time Residual Histograms (SCS_example)',
                 fontsize=14, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(filename, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved {filename}')


def draw_results(sources_all):
    print('\n[4] Plotting the inversion results...')

    _, _, _, init_x, init_topo, init_zrel, init_vel = \
        read_smesh(os.path.join(WORK_DIR, SMEsh))
    moho_x, moho_z = read_interface(os.path.join(WORK_DIR, MOHO))
    sed_x, sed_z = read_interface(os.path.join(WORK_DIR, SED))

    inv_moho_x = inv_moho_z = None
    inv_moho_file = os.path.join(WORK_DIR, 'iface_4.refl')
    if os.path.exists(inv_moho_file):
        inv_moho_x, inv_moho_z = read_interface(inv_moho_file)
        dz = inv_moho_z - np.interp(inv_moho_x, moho_x, moho_z)
        print(f'  Inverted Moho: mean={np.mean(dz):+.3f} km, '
              f'max|d|={np.max(np.abs(dz)):.3f} km, '
              f'z={inv_moho_z.min():.2f}~{inv_moho_z.max():.2f} km')

    inv_smesh = os.path.join(WORK_DIR, 'vgrid_1_vtype1.smesh')
    if not os.path.exists(inv_smesh):
        print('  Warning: vgrid_1_vtype1.smesh not found, '
              'plotting the initial model only')
        return
    _, _, _, inv_x, inv_topo, inv_zrel, inv_vel = read_smesh(inv_smesh)

    src_positions = [(s['x'], min(s['z'], 4.2)) for s in sources_all]

    # Ray mask
    ray_mask = None
    ray_final = os.path.join(WORK_DIR, 'ray_density_final.dat')
    if os.path.exists(ray_final):
        rd_x, rd_z, ray_density = read_ray_density(ray_final)
        for ix_rd in range(len(rd_x)):
            tv = np.interp(rd_x[ix_rd], inv_x, inv_topo)
            ray_density[rd_z < tv, ix_rd] = 0.0
        x_fine, z_grid_plot, _ = build_vel_grid(inv_x, inv_topo, inv_zrel,
                                                inv_vel, nz_grid=400)
        topo_fine = np.interp(x_fine, inv_x, inv_topo)
        ray_mask = build_ray_mask(x_fine, z_grid_plot, rd_x, rd_z,
                                  ray_density, topo=topo_fine)
        print(f'  Ray-mask coverage: {ray_mask.sum()}/{ray_mask.size} '
              f'({ray_mask.sum()/ray_mask.size*100:.1f}%)')

    # ---- Figure 1: velocity model (initial vs inverted) ----
    cmap_vel = make_velocity_cmap()
    vel_levels = np.arange(2.0, 8.01, 0.5)
    vel_label_levels = np.arange(3.0, 8.01, 1.0)
    fig, axes = plt.subplots(2, 1, figsize=(20, 9.2))
    ax = axes[0]
    im0 = plot_velocity_model(
        axes[0], init_x, init_topo, init_zrel, init_vel,
        'Initial Velocity Model (SCS_example)',
        interfaces=[(moho_x, moho_z, '--', 'red', 'Moho (initial)', 1.5),
                    (sed_x, sed_z, '--', 'blue', 'Base of sediments', 1.2)],
        sources=src_positions, contour_levels=vel_levels,
        label_levels=vel_label_levels, cmap=cmap_vel)
    plt.colorbar(im0, ax=ax, label='Vp (km/s)', shrink=0.85)
    ax.legend(fontsize=9, loc='lower right')

    ax = axes[1]
    ifaces = [(moho_x, moho_z, '--', 'red', 'Moho (initial)', 1.2),
              (sed_x, sed_z, '--', 'blue', 'Base of sediments', 1.0)]
    if inv_moho_x is not None:
        ifaces.append((inv_moho_x, inv_moho_z, '-', 'darkred',
                       'Moho (inverted)', 1.8))
    im1 = plot_velocity_model(
        ax, inv_x, inv_topo, inv_zrel, inv_vel,
        'Inverted Velocity Model (ray-covered only)',
        interfaces=ifaces, sources=src_positions, ray_mask=ray_mask,
        contour_levels=vel_levels, label_levels=vel_label_levels,
        cmap=cmap_vel)
    plt.colorbar(im1, ax=ax, label='Vp (km/s)', shrink=0.85)
    ax.legend(fontsize=9, loc='lower right')
    fig.suptitle('SCS_example Inversion: Velocity + Moho', fontsize=14,
                 fontweight='bold')
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(os.path.join(WORK_DIR, 'velocity_models.png'), dpi=150,
                bbox_inches='tight')
    plt.close()
    print('  Saved velocity_models.png')

    # ---- Figure 2: velocity perturbation ----
    vel_init_on_inv = np.full_like(inv_vel, np.nan)
    for ix in range(len(inv_x)):
        z_abs = inv_topo[ix] + inv_zrel
        z_r = z_abs - init_topo[ix]
        ok = (z_r >= 0) & (z_r <= init_zrel[-1])
        if np.any(ok):
            vel_init_on_inv[ok, ix] = np.interp(z_r[ok], init_zrel,
                                                init_vel[:, ix])
    rel_pert = (inv_vel - vel_init_on_inv) / vel_init_on_inv * 100
    rel_pert[~np.isfinite(rel_pert)] = np.nan
    x_grid, z_grid, pert_grid = build_vel_grid(inv_x, inv_topo, inv_zrel,
                                               rel_pert)
    mask = np.isnan(pert_grid)
    if ray_mask is not None:
        mask = mask | (~ray_mask)
    pert_plot = np.ma.array(np.where(np.isnan(pert_grid), 0.0, pert_grid),
                            mask=mask)
    cmap_pert = smooth_colormap(plt.cm.RdBu_r, sigma=10.0)
    fig, ax = plt.subplots(figsize=(20, 5.4))
    vmax_pert = max(5.0, min(12.0, np.nanpercentile(np.abs(pert_grid), 99)))
    im = ax.pcolormesh(x_grid, z_grid, pert_plot, cmap=cmap_pert,
                       vmin=-vmax_pert, vmax=vmax_pert, shading='auto')
    # Draw contours only below the base of sediments (plus a 0.5 km margin so
    # that no fragments touch the interface)
    sed_z_fine = np.interp(x_grid, sed_x, sed_z) + 0.5
    below_sed = z_grid[:, None] >= sed_z_fine[None, :]
    cont_mask = np.isnan(pert_grid) | (~below_sed)
    if ray_mask is not None:
        cont_mask = cont_mask | (~ray_mask)
    # NaN marks the regions without contours (contours break at NaN, so no
    # fragments are left along the mask boundary)
    pert_cont = np.where(cont_mask, np.nan,
                         np.where(np.isnan(pert_grid), 0.0, pert_grid))
    pert_lim = np.floor(vmax_pert / 4.0) * 4.0
    pert_levels = [lv for lv in np.arange(-pert_lim, pert_lim + 1e-6, 4.0)
                   if abs(lv) > 1e-6]
    ax.contour(x_grid, z_grid, pert_cont, levels=pert_levels,
               colors='white', linewidths=1.2, alpha=0.5, zorder=2.4)
    cs = ax.contour(x_grid, z_grid, pert_cont, levels=pert_levels,
                    colors='k', linewidths=0.45, alpha=0.85, zorder=2.5)
    ax.contour(x_grid, z_grid, pert_cont, levels=[0.0], colors='k',
               linewidths=0.9, linestyles='--', alpha=0.7, zorder=2.5)
    # Label only the main contours with |perturbation| >= 8% to avoid the
    # dense small loops at shallow depth
    label_levels = [lv for lv in pert_levels if abs(lv) >= 8.0]
    if label_levels:
        cs_lab = ax.contour(x_grid, z_grid, pert_cont, levels=label_levels,
                            colors='none', zorder=2.5)
        for t in ax.clabel(cs_lab, inline=True, fontsize=7, fmt='%+.0f',
                           colors='k'):
            t.set_bbox(dict(facecolor='white', alpha=0.85, edgecolor='none',
                            pad=0.6))
    ax.fill_between(inv_x, 0, inv_topo, color='white', zorder=1)
    ax.plot(inv_x, inv_topo, 'k-', linewidth=1.0, zorder=2)
    ax.plot(moho_x, moho_z, 'r--', linewidth=1.2,
            label='Moho (initial)', zorder=3)
    ax.plot(sed_x, sed_z, 'b--', linewidth=1.0, label='Base of sediments',
            zorder=3)
    if inv_moho_x is not None:
        ax.plot(inv_moho_x, inv_moho_z, 'r-', linewidth=1.8,
                label='Moho (inverted)', zorder=3)
    plt.colorbar(im, ax=ax, label='Velocity Perturbation (%)', shrink=0.85)
    ax.set_xlim(inv_x.min(), inv_x.max())
    ax.set_ylim(ZMAX_PLOT, 0)
    ax.set_xlabel('Distance (km)')
    ax.set_ylabel('Depth (km)')
    ax.set_title('Velocity Perturbation (Inverted - Initial), ray-covered only',
                 fontsize=13, fontweight='bold')
    ax.legend(fontsize=9, loc='lower right')
    fig.tight_layout()
    plt.savefig(os.path.join(WORK_DIR, 'velocity_perturbation.png'), dpi=150,
                bbox_inches='tight')
    plt.close()
    print('  Saved velocity_perturbation.png')

    # ---- Figure 3: Moho change ----
    if inv_moho_x is not None:
        moho_pert = inv_moho_z - np.interp(inv_moho_x, moho_x, moho_z)
        fig, ax = plt.subplots(figsize=(20, 4.6))
        ax.plot(moho_x, moho_z, 'r--', linewidth=1.8, label='Moho (initial)')
        ax.plot(inv_moho_x, inv_moho_z, 'r-', linewidth=2.0,
                label='Moho (inverted)')
        ax.plot(sed_x, sed_z, 'b--', linewidth=1.0, label='Base of sediments')
        ax2 = ax.twinx()
        ax2.plot(inv_moho_x, moho_pert, 'k-', linewidth=1.0, alpha=0.5)
        ax2.set_ylabel('Moho Perturbation (km)', color='gray')
        ax2.tick_params(axis='y', labelcolor='gray')
        ax2.axhline(0, color='gray', linestyle=':', linewidth=0.8)
        dmax = max(np.max(np.abs(moho_pert)) * 1.15, 0.5)
        ax2.set_ylim(-dmax, dmax)
        ax.set_xlim(moho_x.min(), moho_x.max())
        ax.set_ylim(inv_moho_z.max() + 4, inv_moho_z.min() - 2)
        ax.set_xlabel('Distance (km)')
        ax.set_ylabel('Depth (km)')
        ax.set_title(f'Moho Interface Change (mean={np.mean(moho_pert):+.3f} km, '
                     f'max|d|={np.max(np.abs(moho_pert)):.3f} km, '
                     f'RMS={np.sqrt(np.mean(moho_pert**2)):.3f} km)',
                     fontsize=13, fontweight='bold')
        ax.legend(fontsize=9, loc='upper right')
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        plt.savefig(os.path.join(WORK_DIR, 'moho_change.png'), dpi=150,
                    bbox_inches='tight')
        plt.close()
        print('  Saved moho_change.png')

    # ---- Figure 4: ray density ----
    if os.path.exists(ray_final):
        rd_x, rd_z, ray_density = read_ray_density(ray_final)
        for ix_rd in range(len(rd_x)):
            tv = np.interp(rd_x[ix_rd], inv_x, inv_topo)
            ray_density[rd_z < tv, ix_rd] = 0.0
        fig, ax = plt.subplots(figsize=(20, 5.4))
        rd_plot = ray_density.copy()
        rd_plot[rd_plot <= 0] = np.nan
        vmax_rd = np.nanpercentile(rd_plot, 99) if np.any(~np.isnan(rd_plot)) else 1
        # Use the user-supplied dws.cpt; its 1400~2000 upper part fades to
        # grey-white and clashes with the white background, so only the first
        # 65% (pale green -> dark red) is used to span 0~vmax
        cmap_rd = cpt_colormap(DWS_CPT, 0.0, vmax_rd, name='dws',
                               frac=(0.0, 0.65))
        im = ax.pcolormesh(rd_x, rd_z, rd_plot, cmap=cmap_rd, vmin=0,
                           vmax=vmax_rd, shading='nearest')
        ax.fill_between(inv_x, 0, inv_topo, color='lightblue', alpha=0.6,
                        zorder=2)
        ax.plot(inv_x, inv_topo, 'k-', linewidth=1.2, zorder=3)
        ax.plot(moho_x, moho_z, 'r--', linewidth=1.2, label='Moho (initial)',
                zorder=3)
        if inv_moho_x is not None:
            ax.plot(inv_moho_x, inv_moho_z, 'r-', linewidth=1.5,
                    label='Moho (inverted)', zorder=3)
        ax.plot(sed_x, sed_z, 'b--', linewidth=1.0,
                label='Base of sediments', zorder=3)
        plt.colorbar(im, ax=ax, label='Ray Density (hits/cell)', shrink=0.85)
        ax.set_xlim(inv_x.min(), inv_x.max())
        ax.set_ylim(ZMAX_PLOT, 0)
        ax.set_xlabel('Distance (km)')
        ax.set_ylabel('Depth (km)')
        ax.set_title('Ray Density Map (final model)', fontsize=14,
                     fontweight='bold')
        ax.legend(fontsize=9, loc='lower right')
        fig.tight_layout()
        plt.savefig(os.path.join(WORK_DIR, 'ray_density.png'), dpi=150,
                    bbox_inches='tight')
        plt.close()
        print('  Saved ray_density.png')

    # ---- Figure 5: RMS convergence ----
    plot_rms_convergence(os.path.join(WORK_DIR, 'invert_log_latest.txt'),
                         os.path.join(WORK_DIR, 'rms_convergence.png'))

    # ---- Figure 6: residual histograms ----
    res_init = os.path.join(WORK_DIR, 'residuals_initial.dat')
    res_final_f = os.path.join(WORK_DIR, 'residuals_final.dat')
    if os.path.exists(res_init) and os.path.exists(res_final_f):
        plot_residual_histograms(res_init, res_final_f,
                                 os.path.join(WORK_DIR,
                                              'residual_histograms.png'))
        for f, lbl in [(res_init, 'initial'), (res_final_f, 'final')]:
            res, ph = read_residuals(f)
            msg = [f'  {lbl} model residuals:']
            for pid, name in [(1, 'Pg/Pn'), (3, 'PmP')]:
                sel = res[ph == pid]
                if len(sel):
                    msg.append(f'{name} n={len(sel)} '
                               f'RMS={np.sqrt(np.mean(sel**2))*1000:.1f} ms')
            print('    ' + ', '.join(msg))

    # ---- Figure 7: ray paths ----
    ray_files = sorted([f for f in os.listdir(WORK_DIR)
                        if f.startswith('final_rays_src_') and f.endswith('.dat')])
    if ray_files:
        print(f'\n  [Fig. 7] Reading {len(ray_files)} ray files...')
        all_rays, all_info = [], []
        for rf in ray_files:
            rays, info = read_rays(os.path.join(WORK_DIR, rf))
            all_rays.extend(rays)
            all_info.extend(info)
        print(f'  {len(all_rays)} rays in total')
        if all_rays:
            src_colors = ['#e41a1c', '#377eb8', '#4daf4a', '#984ea3',
                          '#ff7f00', '#a65628', '#f781bf']
            src_ids = sorted(set(i[0] for i in all_info))
            stride = max(1, len(all_rays) // 4000)
            x_grid, z_grid, vel_grid = build_vel_grid(inv_x, inv_topo,
                                                      inv_zrel, inv_vel,
                                                      nz_grid=400)
            cmap_bg = cmap_vel
            bg_mask = np.isnan(vel_grid)
            if ray_mask is not None:
                bg_mask = bg_mask | (~ray_mask)
            vel_plot = np.ma.array(np.where(np.isnan(vel_grid), VMIN, vel_grid),
                                   mask=bg_mask)
            fig, ax = plt.subplots(figsize=(20, 6.6))
            im = ax.pcolormesh(x_grid, z_grid, vel_plot, cmap=cmap_bg,
                               vmin=VMIN, vmax=VMAX, shading='auto')
            ax.fill_between(inv_x, 0, inv_topo, color='white', zorder=2)
            ax.plot(inv_x, inv_topo, 'k-', linewidth=1.2, zorder=3)
            if inv_moho_x is not None:
                ax.plot(inv_moho_x, inv_moho_z, 'r-', linewidth=1.2,
                        label='Moho (inverted)', zorder=3)
            ax.plot(sed_x, sed_z, 'b--', linewidth=1.0,
                    label='Base of sediments', zorder=3)
            n_drawn = 0
            for k, (ray, inf) in enumerate(zip(all_rays, all_info)):
                if k % stride != 0:
                    continue
                # Drop the vertical segments in the water layer so that they do
                # not obscure the model
                z_floor = np.interp(ray[:, 0], inv_x, inv_topo)
                sel = ray[:, 1] >= z_floor - 1e-6
                if sel.sum() < 2:
                    continue
                c = src_colors[src_ids.index(inf[0]) % len(src_colors)]
                ax.plot(ray[sel, 0], ray[sel, 1], '-', color=c, linewidth=0.25,
                        alpha=0.4, zorder=4)
                n_drawn += 1
            for sx, sz in src_positions:
                ax.plot(sx, sz, 'v', color='magenta', markersize=9,
                        markeredgecolor='k', markeredgewidth=0.6, zorder=10)
            plt.colorbar(im, ax=ax, label='Vp (km/s)', shrink=0.85)
            ax.set_xlim(inv_x.min(), inv_x.max())
            ax.set_ylim(ZMAX_PLOT, 0)
            ax.set_xlabel('Distance (km)')
            ax.set_ylabel('Depth (km)')
            ax.set_title(f'Ray Paths on Final Model ({n_drawn}/{len(all_rays)} '
                         f'rays shown, {len(src_ids)} OBS sources)',
                         fontsize=13, fontweight='bold')
            fig.tight_layout()
            plt.savefig(os.path.join(WORK_DIR, 'ray_paths.png'), dpi=150,
                        bbox_inches='tight')
            plt.close()
            print('  Saved ray_paths.png')

    draw_summary_panel(sources_all)


# ============================================================
# Multi-panel summary figure
# ============================================================
def draw_summary_panel(sources_all):
    """Five-panel figure: initial model / ray density / traveltime residuals /
    RMS convergence / final model"""
    print('\n[5] Plotting the multi-panel summary figure...')
    inv_smesh = os.path.join(WORK_DIR, 'vgrid_1_vtype1.smesh')
    if not os.path.exists(inv_smesh):
        print('  Warning: inverted model missing, skipping the summary figure')
        return

    _, _, _, init_x, init_topo, init_zrel, init_vel = \
        read_smesh(os.path.join(WORK_DIR, SMEsh))
    _, _, _, inv_x, inv_topo, inv_zrel, inv_vel = read_smesh(inv_smesh)
    moho_x, moho_z = read_interface(os.path.join(WORK_DIR, MOHO))
    sed_x, sed_z = read_interface(os.path.join(WORK_DIR, SED))
    inv_moho_x = inv_moho_z = None
    if os.path.exists(os.path.join(WORK_DIR, 'iface_4.refl')):
        inv_moho_x, inv_moho_z = read_interface(os.path.join(WORK_DIR,
                                                             'iface_4.refl'))

    cmap_vel = make_velocity_cmap()
    vel_levels = np.arange(2.0, 8.01, 0.5)
    vel_label_levels = np.arange(4.0, 8.01, 1.0)
    src_positions = [(s['x'], min(s['z'], 4.2)) for s in sources_all]

    fig = plt.figure(figsize=(14, 19))
    # Reserve a narrow right-hand column for the colour bars so that they do not
    # squeeze the main panels (a/b/e and c/d keep the same width)
    gs = fig.add_gridspec(5, 2, width_ratios=[1.0, 0.018],
                          height_ratios=[2.35, 1.95, 1.05, 0.95, 2.35],
                          hspace=0.40, wspace=0.035, left=0.07, right=0.94,
                          top=0.925, bottom=0.04)
    panel_font = 12

    # (a) Initial model
    ax = fig.add_subplot(gs[0, 0])
    im = plot_velocity_model(
        ax, init_x, init_topo, init_zrel, init_vel,
        '(a) Initial velocity model',
        interfaces=[(moho_x, moho_z, '--', 'red', 'Moho (initial)', 1.4),
                    (sed_x, sed_z, '--', 'blue', 'Base of sediments', 1.1)],
        sources=src_positions, contour_levels=vel_levels,
        label_levels=vel_label_levels, cmap=cmap_vel)
    ax.set_title('(a) Initial velocity model', fontsize=panel_font,
                 fontweight='bold')
    ax.legend(fontsize=8, loc='lower left', framealpha=0.9)
    fig.colorbar(im, cax=fig.add_subplot(gs[0, 1]), label='Vp (km/s)')

    # Ray density and mask
    rd_x = rd_z = ray_density = ray_mask = None
    ray_final = os.path.join(WORK_DIR, 'ray_density_final.dat')
    if os.path.exists(ray_final):
        rd_x, rd_z, ray_density = read_ray_density(ray_final)
        for ix_rd in range(len(rd_x)):
            tv = np.interp(rd_x[ix_rd], inv_x, inv_topo)
            ray_density[rd_z < tv, ix_rd] = 0.0
        x_fine, z_grid_plot, _ = build_vel_grid(inv_x, inv_topo, inv_zrel,
                                                inv_vel, nz_grid=400)
        topo_fine = np.interp(x_fine, inv_x, inv_topo)
        ray_mask = build_ray_mask(x_fine, z_grid_plot, rd_x, rd_z,
                                  ray_density, topo=topo_fine)

    # (b) Ray density
    ax = fig.add_subplot(gs[1, 0])
    if ray_density is not None:
        rd_plot = ray_density.copy()
        rd_plot[rd_plot <= 0] = np.nan
        vmax_rd = np.nanpercentile(rd_plot, 99)
        cmap_rd = cpt_colormap(DWS_CPT, 0.0, vmax_rd, name='dws',
                               frac=(0.0, 0.65))
        im = ax.pcolormesh(rd_x, rd_z, rd_plot, cmap=cmap_rd, vmin=0,
                           vmax=vmax_rd, shading='nearest')
        fig.colorbar(im, cax=fig.add_subplot(gs[1, 1]), label='Ray density')
    ax.fill_between(inv_x, 0, inv_topo, color='lightblue', alpha=0.6, zorder=1)
    ax.plot(inv_x, inv_topo, 'k-', linewidth=1.0, zorder=2)
    ax.plot(moho_x, moho_z, 'r--', linewidth=1.1, zorder=3,
            label='Moho (initial)')
    if inv_moho_x is not None:
        ax.plot(inv_moho_x, inv_moho_z, 'r-', linewidth=1.4, zorder=3,
                label='Moho (inverted)')
    ax.plot(sed_x, sed_z, 'b:', linewidth=1.0, zorder=3,
            label='Base of sediments')
    ax.set_xlim(inv_x.min(), inv_x.max())
    ax.set_ylim(ZMAX_PLOT, 0)
    ax.set_xlabel('')
    ax.set_ylabel('Depth (km)')
    ax.set_title('(b) Ray density', fontsize=panel_font, fontweight='bold')
    ax.legend(fontsize=8, loc='lower left', framealpha=0.9)

    # (c) Traveltime residual histogram
    ax = fig.add_subplot(gs[2, 0])
    res_init = os.path.join(WORK_DIR, 'residuals_initial.dat')
    res_final = os.path.join(WORK_DIR, 'residuals_final.dat')
    if os.path.exists(res_init) and os.path.exists(res_final):
        res_i, ph_i = read_residuals(res_init)
        res_f, ph_f = read_residuals(res_final)
        bins = np.linspace(-0.8, 0.8, 81)
        ri = res_i[(res_i >= -0.8) & (res_i <= 0.8)]
        ax.hist(ri, bins=bins, histtype='step',
                color='gray', linewidth=1.2, density=True,
                label=f'Initial (RMS={np.sqrt(np.mean(res_i**2))*1000:.0f} ms)')
        for pid, lbl, c in [(1, 'Pg/Pn', 'tab:blue'), (3, 'PmP', 'tab:red')]:
            sel = res_f[(ph_f == pid) & (res_f >= -0.8) & (res_f <= 0.8)]
            if len(sel):
                full = res_f[ph_f == pid]
                ax.hist(sel, bins=bins, histtype='step',
                        color=c, linewidth=1.4, density=True,
                        label=f'{lbl} (RMS={np.sqrt(np.mean(full**2))*1000:.0f} ms)')
        ax.axvline(0, color='k', linestyle='--', linewidth=0.9)
        ax.set_xlim(-0.8, 0.8)
    ax.set_xlabel('Traveltime residual (s)')
    ax.set_ylabel('Density')
    ax.set_title('(c) Traveltime residuals', fontsize=panel_font,
                 fontweight='bold')
    ax.legend(fontsize=8, loc='upper left', framealpha=0.9)
    ax.grid(True, alpha=0.25)

    # (d) RMS convergence
    ax = fig.add_subplot(gs[3, 0])
    iters, rms_vals, rms_new_vals = read_rms_series(
        os.path.join(WORK_DIR, 'invert_log_latest.txt'))
    if iters:
        ax.plot(iters, np.array(rms_vals) * 1000, 'o-', color='tab:blue',
                markersize=4.5, linewidth=1.5, label='RMS')
        ax.annotate(f'{rms_vals[-1]*1000:.0f} ms',
                    xy=(iters[-1], rms_vals[-1] * 1000),
                    xytext=(-42, 8), textcoords='offset points', fontsize=8)
        ax.set_xticks(iters)
        ax.set_ylim(0, max(rms_vals) * 1000 * 1.12)
    ax.set_xlabel('Iteration')
    ax.set_ylabel('RMS (ms)')
    ax.set_title('(d) RMS convergence', fontsize=panel_font, fontweight='bold')
    ax.legend(fontsize=8, loc='lower left', framealpha=0.9)
    ax.grid(True, alpha=0.25)

    # (e) Final velocity model
    ax = fig.add_subplot(gs[4, 0])
    ifaces = [(moho_x, moho_z, '--', 'red', 'Moho (initial)', 1.1),
              (sed_x, sed_z, ':', 'blue', 'Base of sediments', 1.0)]
    if inv_moho_x is not None:
        ifaces.append((inv_moho_x, inv_moho_z, '-', 'darkred',
                       'Moho (inverted)', 1.8))
    im = plot_velocity_model(
        ax, inv_x, inv_topo, inv_zrel, inv_vel,
        '(e) Final velocity model',
        interfaces=ifaces, sources=src_positions, ray_mask=ray_mask,
        contour_levels=vel_levels, label_levels=vel_label_levels,
        cmap=cmap_vel)
    ax.set_title('(e) Final velocity model', fontsize=panel_font,
                 fontweight='bold')
    ax.legend(fontsize=8, loc='lower left', framealpha=0.9)
    fig.colorbar(im, cax=fig.add_subplot(gs[4, 1]), label='Vp (km/s)')

    fig.suptitle('Joint inversion of velocity and Moho for the SCS OBS profile',
                 fontsize=14, fontweight='bold', y=0.985)
    out = os.path.join(WORK_DIR, 'summary_panel.png')
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  Saved {os.path.basename(out)}')


# ============================================================
# Main
# ============================================================
def main():
    print('=' * 62)
    print('  SCS_example field-data inversion (FMT2D: velocity + Moho)')
    print('=' * 62)

    sources_all, receivers = read_ttimes(os.path.join(DATA_DIR, GEOM))
    n_pg = sum(1 for r in receivers if r['phase'] == 1)
    n_pmp = sum(1 for r in receivers if r['phase'] == 3)
    print(f'\n  Survey geometry: {len(sources_all)} OBS sources, '
          f'{len(receivers)} traveltime picks (Pg/Pn {n_pg}, PmP {n_pmp})')

    if '--plot-only' in sys.argv:
        print('  --plot-only: skip the inversion and the forward modelling, '
              'only replot the summary figure')
        draw_summary_panel(sources_all)
        return

    prepare_workdir()
    run_inversion()
    draw_summary_panel(sources_all)

    print('\n' + '=' * 62)
    print(f'  Done! Results saved to: {WORK_DIR}')
    print('=' * 62)


if __name__ == '__main__':
    main()
