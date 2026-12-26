"""Command line: ``python -m pysasfit.cad [file]`` opens the window, ``... info|view|calc|pattern FILE`` runs on the
command line, ``... readers [STEPFILE]`` lists the ways of reading STEP files that are found (and tries them)."""
from __future__ import annotations

import argparse
import sys

import numpy as np

from . import io, formfactor as ff


def _add_load_args(p):
    p.add_argument('file', help='STL or STEP file')
    p.add_argument('--unit', choices=sorted(io.UNITS_NM), default=None,
                   help='unit of the CAD coordinates (default: nm)')
    p.add_argument('--scale', type=float, default=None, help='extra factor (nm per coordinate unit)')
    p.add_argument('--deflection', type=float, default=1e-3,
                   help='STEP tessellation tolerance relative to the bounding-box diagonal [1e-3]')
    p.add_argument('--angular', type=float, default=0.1, help='STEP tessellation angle in rad [0.1]')
    p.add_argument('--step-reader', default=None, choices=('auto',) + io.STEP_READERS,
                   help='how STEP files are read (default: Settings -> Preferences -> pyCADsas, i.e. auto)')


def _load(a):
    return io.load(a.file, scale=a.scale, unit=a.unit, deflection=a.deflection, angular=a.angular,
                   reader=a.step_reader)


def _readers(path=None):
    """Print the STEP readers that are found; with a file, read it with each of them."""
    import time
    print("STEP readers (automatic: the first that works, in this order):")
    rows = io.step_readers()
    for name, ok, detail in rows:
        print(f"  {name:10s} {'found    ' if ok else 'not found'}  {detail}")
    if path:
        print(f"\nreading {path}:")
        for name, ok, _ in rows:
            if not ok:
                continue
            t0 = time.time()
            try:
                v, t = io.read_step(path, reader=name)
                print(f"  {name:10s} OK  {len(t)} triangles  ({time.time() - t0:.1f} s)")
            except Exception as exc:  # noqa: BLE001
                print(f"  {name:10s} FAILED: {exc}")
    return 0 if any(ok for _, ok, _ in rows) else 1


def _qgrid(a, P):
    qmin = a.qmin if a.qmin else 0.05 / P.rmax
    qmax = a.qmax if a.qmax else 30.0 / P.rmax
    return np.geomspace(qmin, qmax, a.nq)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == 'readers':
        return _readers(argv[1] if len(argv) > 1 else None)
    if not argv or (len(argv) == 1 and not argv[0].startswith('-') and argv[0] not in ('info', 'view', 'calc', 'pattern')):
        from .gui import main as gui_main            # no command: the window (optionally with a file)
        return gui_main([sys.argv[0]] + argv)
    ap = argparse.ArgumentParser(prog='python -m pysasfit.cad', description=__doc__)
    sub = ap.add_subparsers(dest='cmd', required=True)

    p = sub.add_parser('info', help='print geometry summary'); _add_load_args(p)

    p = sub.add_parser('view', help='show the 3D model'); _add_load_args(p)
    p.add_argument('--save', help='save the figure instead of opening a window')

    p = sub.add_parser('calc', help='orientation-averaged I(q) (Wuttke polyhedron form factor)')
    _add_load_args(p)
    p.add_argument('--qmin', type=float, default=0.0, help='nm^-1 (default 0.05/r_max)')
    p.add_argument('--qmax', type=float, default=0.0, help='nm^-1 (default 30/r_max)')
    p.add_argument('--nq', type=int, default=200)
    p.add_argument('--phi', type=float, default=1.0, help='particle volume fraction [1]')
    p.add_argument('--drho', type=float, default=1.0, help='contrast in 1e-6 A^-2 [1]')
    p.add_argument('--max-order', type=int, default=300, help='cap of the orientation quadrature order')
    p.add_argument('--out', help='write q, I(q), P(q) as text')
    p.add_argument('--save', help='save a report figure (png/pdf/svg) instead of opening a window')
    p.add_argument('--no-plot', action='store_true')

    p = sub.add_parser('pattern', help='2D detector pattern for a fixed orientation')
    _add_load_args(p)
    p.add_argument('--qmax', type=float, default=0.0)
    p.add_argument('--n', type=int, default=256, help='pixels per axis')
    p.add_argument('--euler', type=float, nargs=3, default=(0, 0, 0), metavar=('A', 'B', 'G'),
                   help='orientation: Rz(A) Ry(B) Rx(G) in degrees')
    p.add_argument('--phi', type=float, default=1.0)
    p.add_argument('--drho', type=float, default=1.0)
    p.add_argument('--save')

    a = ap.parse_args(argv)
    P = _load(a)
    print(P.summary())
    if a.cmd == 'info':
        return 0

    import matplotlib
    if getattr(a, 'save', None):
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from . import viewer

    if a.cmd == 'view':
        mv = viewer.plot_model(P, size=640)
        mv.ax.figure.set_size_inches(6, 6)
    elif a.cmd == 'calc':
        q = _qgrid(a, P)
        form2 = ff.powder_average(P, q, max_order=a.max_order)
        I = ff.to_cm1(P, form2, a.phi, a.drho)
        if a.out:
            np.savetxt(a.out, np.column_stack([q, I, form2 / P.volume ** 2]),
                       header=f'q[1/nm]  I[1/cm] (phi={a.phi}, drho={a.drho}e-6/A^2)  P(q)=<|F|^2>/V^2\n'
                              f'file={a.file} V={P.volume:.8g} nm^3 Rg={P.rg:.8g} nm', encoding='utf-8')
            print(f'wrote {a.out}')
        if a.no_plot and not a.save:
            return 0
        viewer.report_figure(P, q, I, title=a.file)
    else:
        qmax = a.qmax if a.qmax else 12.0 / P.rmax
        g = np.linspace(-qmax, qmax, a.n)
        qx, qy = np.meshgrid(g, g)
        R = ff.rotation_matrix(*a.euler)
        I2 = ff.intensity_2d(P, qx, qy, rotation=R, phi=a.phi, drho=a.drho)
        fig = plt.figure(figsize=(10.4, 4.6), constrained_layout=True)
        mv = viewer.plot_model(P, fig.add_subplot(1, 2, 1))
        fig._modelview = mv
        viewer.plot_pattern2d(qmax, I2, fig.add_subplot(1, 2, 2))
    if getattr(a, 'save', None):
        plt.gcf().savefig(a.save, dpi=160)
        print(f'saved {a.save}')
    else:
        plt.show()
    return 0


if __name__ == '__main__':
    sys.exit(main())
