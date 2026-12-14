#!/usr/bin/env python3
"""Column cross-section ("Column Configuration") - 1:1 port of AberGRA.cpp.

The original Windows program draws the whole column into the *Column
Configuration* pane.  The drawing routines live in ``AberGRA.cpp`` /
``potCOM.cpp``::

    Plot_Column_Configuration()             AberGRA.cpp:2193
    Set_Max_Column_Radius()                 AberGRA.cpp:2480
    Get_Rmax()                              AberGRA.cpp:2528
    Set_Column_Scale()                      AberGRA.cpp:2471
    Draw_Inter_Image_And_Aperture_Plane()   AberGRA.cpp:620
    Write_Column_Text()                     AberGRA.cpp:2674
    Plot_Each_Optical_Element()             AberGRA.cpp:2283
    Set_Column_Graph()                      AberGRA.cpp:2566
    Plot_Component_Graph()                  potCOM.cpp:269
    Plot_Component()                        AberGRA.cpp:1990
    Plot_Grid_Line()                        AberGRA.cpp:2008

For every magnetic lens the program re-reads the FEM mesh ``<root>.dat`` and
draws each component (polepiece = black, coil = red) as four *grid polylines*,
i.e. it walks the real curved mesh nodes instead of using a rectangle.  The
shape is then mirrored about the optical axis and, when the mesh declares
``symmetry != 0``, also mirrored in z.  ``r_scale = z_scale`` is forced, so the
picture is geometrically true.

Geometry is kept in plain Python (no Qt) so it can be inspected head-less; the
Qt widget :class:`ColumnDiagram` only renders it.

Command line::

    python optics_layout.py "Cal(CL1,OL2).DAT" column.png [width] [height]
"""

from __future__ import annotations

import math
import os
import sys

__all__ = [
    "Plane", "ElementShape", "ColumnModel", "BeamRays",
    "build_model", "build_beam", "draw_column", "render_png",
    "ColumnDiagram", "DEFAULT_PALETTE",
]


# ---------------------------------------------------------------------------
# palette (original: polepiece black, coil red, aperture blue)
# ---------------------------------------------------------------------------
DEFAULT_PALETTE = {
    "bg":        "#ffffff",
    "frame":     "#000000",
    "axis":      "#7a7a7a",
    "polepiece": "#101010",
    "coil":      "#d00000",
    "aperture":  "#0000d0",
    "image":     "#404040",
    "text":      "#000000",
    "dim":       "#8a5a00",
    "tick":      "#606060",
    "grid":      "#c8c8c8",
    # electron-beam trajectories (only drawn when the "Beam trace" box is on)
    "ray_axial": "#1f6feb",       # axial (object-side) pencil, ra
    "ray_marg":  "#e0651a",       # marginal (aperture-limited) pencil, rb_display
    "ray_edge":  "#25a55f",       # outermost pencil rays
}

# mesh component list -> colour key   (potCOM.cpp Plot_Component_Graph)
_COMPONENTS = (
    ("lens_pl",   "polepiece"),   # Lens Polepiece / Lens Circuit
    ("lens_coil", "coil"),        # Lens Coil     / Lens Circuit
    ("lens_el",   "polepiece"),   # Lens Electrode
    ("lens_diel", "coil"),        # dielectric
)


# ---------------------------------------------------------------------------
# model containers
# ---------------------------------------------------------------------------
class Plane:
    """A plane drawn across the column axis."""

    __slots__ = ("kind", "z", "label", "value", "ap_dia")

    def __init__(self, kind, z, label=None, value=None, ap_dia=0.0):
        self.kind = kind          # object | aperture | image | final
        self.z = z                # mm
        self.label = label or kind.upper()
        self.value = value        # extra text (e.g. aperture diameter)
        # real hole diameter in mm - the picture draws the gap at this size,
        # so the aperture is only visible when the view is magnified
        self.ap_dia = ap_dia

    def __repr__(self):
        return "<Plane %s z=%.3f>" % (self.kind, self.z)


class ElementShape:
    """One drawn mesh component (polepiece / coil) of one lens.

    ``polys`` holds the four grid polylines in mm.  Mirroring about the axis is
    done by the renderer, exactly like the original (it negates ``node.r`` and
    re-draws the component).
    """

    __slots__ = ("kind", "lens", "name", "colour", "polys",
                 "z0", "z1", "r0", "r1")

    def __init__(self, kind, lens, name, colour):
        self.kind = kind          # polepiece | coil
        self.lens = lens          # 1-based lens index
        self.name = name          # element file name, e.g. "CL1.AXB"
        self.colour = colour
        self.polys = []
        self.z0 = +1.0e30
        self.z1 = -1.0e30
        self.r0 = 0.0
        self.r1 = 0.0

    def add_poly(self, pts):
        if len(pts) < 2:
            return
        self.polys.append(pts)
        for z, r in pts:
            self.z0 = min(self.z0, z)
            self.z1 = max(self.z1, z)
            self.r0 = min(self.r0, r)
            self.r1 = max(self.r1, r)

    def bbox(self):
        return self.z0, self.z1, self.r0, self.r1

    def __repr__(self):
        return "<%s lens%d z %.2f..%.2f r %.2f..%.2f>" % (
            self.kind, self.lens, self.z0, self.z1, self.r0, self.r1)


class _Lens:
    """One optical element of the column (mag lens / ele lens / deflector)."""

    __slots__ = ("index", "file", "zc", "scale", "rmax", "z_start", "z_end",
                 "b_peak", "shapes", "mesh_found", "mesh_path")

    def __init__(self, index, fname, zc, scale):
        self.index = index
        self.file = fname
        self.zc = zc              # mm, global (zlb)
        self.scale = scale        # scalb
        self.rmax = 0.0
        self.z_start = None
        self.z_end = None
        self.b_peak = 0.0
        self.shapes = []
        self.mesh_found = False
        self.mesh_path = None

    @property
    def stem(self):
        return os.path.splitext(os.path.basename(self.file))[0]

    @property
    def length(self):
        if self.z_start is None:
            return 0.0
        return self.z_end - self.z_start


class BeamRays:
    """The electron-beam pencils, ready to be overlaid on the column.

    ``Plot_Pencil_Rays`` / ``Set_Same_Scale_For_Ray_Pencils``
    (AberGRA.cpp:378/424) build the pencil from the two fundamental rays::

        rb  = rays.rb_display   (the ray that crosses the axis at the aperture)
        ra  = rays.ra           (the axial ray, launched on the axis)
        factor = 0.5 * max|rb| / max|ra|

        up  = rb + factor*ra        (aperture edge, one side)
        mid = rb                    (aperture centre)
        lo  = rb - factor*ra        (aperture edge, other side)

    and mirror all three about the axis, which is what the nine curves of the
    original pencil plot are.  The trajectory shape is therefore exact; only
    the transverse magnitude is normalised (``r_max`` of the pencil), because
    the physical beam is micrometres wide and would be invisible next to a
    100 mm lens bore.  ``scale`` is the factor that maps the pencil back onto
    the column's own r axis so the renderer can draw it in place.
    """

    __slots__ = ("z", "ra", "rb", "polys", "r_max", "scale", "note", "factor")

    def __init__(self):
        self.z = []               # mm
        self.ra = []              # mm, axial ray
        self.rb = []              # mm, aperture ray
        self.polys = []           # [(palette key, [(z, r), ...]), ...]
        self.r_max = 0.0          # max |r| of the pencil (p_max)
        self.scale = 1.0          # multiply r by this to draw on the column
        self.note = ""
        self.factor = 0.0         # Set_Same_Scale_For_Ray_Pencils() factor

    def physical_scale(self, ap_dia_mm, z_ap_mm):
        """Scale that draws the pencil at its *real* size.

        The rays are normalised, so their absolute size is arbitrary; the one
        hard fact is that the beam is clipped by the aperture.  At the aperture
        plane the pencil half width is ``factor * |ra|``, and that must equal
        the hole radius, which fixes the true scale.
        """
        if self.factor <= 0.0 or ap_dia_mm <= 0.0 or len(self.z) < 2:
            return 0.0
        ra_ap = None
        for i in range(1, len(self.z)):
            z0, z1 = self.z[i - 1], self.z[i]
            if z0 <= z_ap_mm <= z1 and z1 != z0:
                t = (z_ap_mm - z0) / (z1 - z0)
                ra_ap = self.ra[i - 1] + t * (self.ra[i] - self.ra[i - 1])
                break
        if ra_ap is None:
            nearest = min(range(len(self.z)),
                          key=lambda i: abs(self.z[i] - z_ap_mm))
            ra_ap = self.ra[nearest]
        width = abs(self.factor * ra_ap)
        if width <= 0.0:
            return 0.0
        return (0.5 * ap_dia_mm) / width

    def __bool__(self):
        return bool(self.polys)


class ColumnModel:
    """Everything the drawing needs, in millimetres."""

    def __init__(self):
        self.title = ""
        self.z_obj = 0.0
        self.z_img = 0.0
        self.planes = []          # list[Plane], sorted by z
        self.lenses = []          # list[_Lens]
        self.r_max = 0.0          # Set_Max_Column_Radius()
        self.notes = []           # human readable warnings
        self.beam = None          # BeamRays or None (see build_beam)

    # -- derived -----------------------------------------------------------
    @property
    def span(self):
        return self.z_img - self.z_obj

    def plane(self, kind):
        for p in self.planes:
            if p.kind == kind:
                return p
        return None

    def all_shapes(self):
        for L in self.lenses:
            for s in L.shapes:
                yield L, s

    def summary_lines(self):
        """One block of text per lens (used by the legend)."""
        out = []
        for L in self.lenses:
            if L.z_start is None:
                out.append("ML%d  %s   (mesh not found)" % (L.index, L.stem))
                out.append("")
                continue
            out.append("ML%d  %s" % (L.index, L.stem))
            out.append("   zc      %+9.2f mm" % L.zc)
            out.append("   z       %+9.2f .. %+9.2f mm"
                       % (L.z_start, L.z_end))
            out.append("   length  %9.2f mm" % (L.z_end - L.z_start))
            out.append("   r max   %9.2f mm" % L.rmax)
            if L.b_peak:
                out.append("   |B|max  %9.4f T" % L.b_peak)
            out.append("")
        return out


# ---------------------------------------------------------------------------
# mesh .dat lookup  (Plot_Each_Optical_Element: "<root>.AXB" -> "<root>.dat")
# ---------------------------------------------------------------------------
def _find_mesh(field_name, search_dirs):
    stem = os.path.splitext(os.path.basename(field_name))[0].lower()
    want = stem + ".dat"
    for d in search_dirs:
        for cand in (stem + ".dat", stem.upper() + ".dat"):
            path = os.path.join(d, cand) if d else cand
            if os.path.isfile(path):
                return path
    for d in search_dirs:                       # Windows case-insensitive
        try:
            entries = os.listdir(d or ".")
        except OSError:
            continue
        for e in entries:
            if e.lower() == want:
                return os.path.join(d, e) if d else e
    return None


# ---------------------------------------------------------------------------
# geometry extraction (Set_Column_Graph + Plot_Component)
# ---------------------------------------------------------------------------
def _elem_polylines(mesh, e, zc_m, scale):
    """Four grid polylines of one component, in mm.

    Mirrors ``Plot_Component`` (AberGRA.cpp:1990)::

        Plot_Grid_Line(z, r, node1, node2, 1, FS)     // along +i
        Plot_Grid_Line(z, r, node3, node4, 1, FS)
        Plot_Grid_Line(z, r, node1, node3, i1, FS)    // along +j
        Plot_Grid_Line(z, r, node2, node4, i1, FS)
    """
    i1 = int(mesh.i1)
    z = mesh.z
    r = mesh.r

    def pt(j, i):
        n = (j - 1) * i1 + i
        return ((float(z[n]) * scale + zc_m) * 1.0e3,
                float(r[n]) * scale * 1.0e3)

    ja, jb, ia, ib = int(e.ja), int(e.jb), int(e.ia), int(e.ib)
    if min(ja, jb, ia, ib) < 1:
        return []

    out = []
    out.append([pt(ja, i) for i in range(ia, ib + 1)])
    out.append([pt(jb, i) for i in range(ia, ib + 1)])
    out.append([pt(j, ia) for j in range(ja, jb + 1)])
    out.append([pt(j, ib) for j in range(ja, jb + 1)])
    return out


def _mesh_shapes(mesh, lens_index, fname, zc_m, scale, sink):
    """Append every component of one mesh to ``sink``; return (zmin,zmax,rmax)."""
    zmin = zmax = None
    rmax = 0.0

    for attr, kind in _COMPONENTS:
        comps = getattr(mesh, attr, None)
        if not comps:
            continue
        for e in comps:
            polys = _elem_polylines(mesh, e, zc_m, scale)
            if not polys:
                continue
            sh = ElementShape(kind, lens_index, fname,
                              DEFAULT_PALETTE[kind])
            for pts in polys:
                sh.add_poly(pts)
            sink.append(sh)
            zmin = sh.z0 if zmin is None else min(zmin, sh.z0)
            zmax = sh.z1 if zmax is None else max(zmax, sh.z1)
            rmax = max(rmax, abs(sh.r0), abs(sh.r1))

    # Get_Rmax() reads the outermost mesh line, i.e. the largest r on the grid
    try:
        nmax = int(mesh.i1) * int(mesh.j1)
        for n in range(1, nmax + 1):
            rmax = max(rmax, abs(float(mesh.r[n])) * scale * 1.0e3)
    except Exception:
        pass

    return zmin, zmax, rmax


# ---------------------------------------------------------------------------
# electron-beam trajectories  (Plot_Pencil_Rays, AberGRA.cpp:424)
# ---------------------------------------------------------------------------
def _frac_scale(r_vis, r_beam):
    """Factor that maps the pencil onto the drawing (never enlarges)."""
    if r_beam <= 0.0:
        return 0.0
    return float(r_vis) / float(r_beam)


def build_beam(tracer, r_target=None):
    """Build the :class:`BeamRays` pencil from a finished trace.

    ``r_target`` is the radius the pencil should be drawn at (millimetres on
    the column's r axis).  When it is ``None`` the pencil is left at its
    natural size and ``scale`` is 1.
    """
    rays = getattr(tracer, "rays", None)
    col = getattr(tracer, "col", None)
    if rays is None or col is None:
        return None
    nj = int(getattr(col, "nj", 0))
    if nj < 2:
        return None
    if not rays.z or len(rays.z) <= nj:
        return None

    beam = BeamRays()
    ra_mm = [0.0] * (nj + 1)
    rb_mm = [0.0] * (nj + 1)
    z_mm = [0.0] * (nj + 1)
    for j in range(1, nj + 1):
        z_mm[j] = float(rays.z[j]) * 1.0e3
        ra_mm[j] = float(rays.ra[j]) * 1.0e3
        try:
            rb_mm[j] = float(rays.rb_display[j]) * 1.0e3
        except (AttributeError, IndexError):
            rb_mm[j] = float(rays.rb[j]) * 1.0e3

    if not any(math.isfinite(v) for v in ra_mm[1:]) or \
            not any(math.isfinite(v) for v in rb_mm[1:]):
        beam.note = "rays are not finite"
        return beam

    ra_max = max(abs(v) for v in ra_mm[1:])
    rb_max = max(abs(v) for v in rb_mm[1:])
    if ra_max <= 0.0:
        beam.note = "axial ray is degenerate"
        return beam

    # Set_Same_Scale_For_Ray_Pencils(): factor = 0.5 * max|rb| / max|ra|
    factor = 0.5 * rb_max / ra_max
    beam.factor = factor

    def clean(seq):
        return [v if math.isfinite(v) else 0.0 for v in seq]

    up = clean([rb_mm[j] + factor * ra_mm[j] for j in range(1, nj + 1)])
    mid = clean([rb_mm[j] for j in range(1, nj + 1)])
    lo = clean([rb_mm[j] - factor * ra_mm[j] for j in range(1, nj + 1)])
    zs = [z_mm[j] for j in range(1, nj + 1)]

    # p_max as the original computes it (max over the two edge pencils)
    p_max = 0.0
    for v in up + lo:
        if abs(v) > p_max:
            p_max = abs(v)
    if p_max <= 0.0:
        p_max = max(abs(v) for v in mid) or 1.0

    beam.z = zs
    beam.ra = ra_mm[1:]
    beam.rb = rb_mm[1:]
    beam.r_max = p_max

    # three pencils, mirrored about the axis (the original's nine curves)
    for key, seq in (("ray_edge", up), ("ray_marg", mid), ("ray_edge", lo)):
        beam.polys.append((key, list(zip(zs, seq))))
        beam.polys.append((key, list(zip(zs, [-v for v in seq]))))

    if r_target is not None and r_target > 0.0:
        beam.scale = _frac_scale(r_target, p_max)
    else:
        beam.scale = 1.0
    return beam


def _polepiece_bore(model, frac=0.86):
    """Smallest polepiece bore radius of the column (drawing radius for the beam).

    The beam cannot be wider than the lens bore, so the pencil is fitted into
    ``frac`` of the tightest bore and the free gaps where the aperture or the
    object/image planes sit come out naturally.
    """
    best = None
    for lens in model.lenses:
        for sh in lens.shapes:
            if sh.kind != "polepiece":
                continue
            for pts in sh.polys:
                for _z, r in pts:
                    r = abs(r)
                    if r <= 1.0e-9:
                        continue
                    if best is None or r < best:
                        best = r
    if best is None:
        return None
    return best * frac


def build_model(tracer, dat_path=None, search_dirs=None):
    """Build a :class:`ColumnModel` from a finished :mod:`optics_trace` trace."""
    import optics_fem

    f = tracer.f
    model = ColumnModel()
    model.title = (getattr(f, "title", "") or "").strip()
    model.z_obj = f.zoa * 1.0e3
    model.z_img = f.zia * 1.0e3

    # ---- planes ---------------------------------------------------------
    model.planes.append(Plane("object", f.zoa * 1e3, "OBJ"))
    if getattr(f, "nap", 1) and getattr(f, "ap_dia", 0.0) > 0.0:
        model.planes.append(
            Plane("aperture", f.zap * 1e3, "AP",
                  "D %.1f um" % (f.ap_dia * 1e6),
                  ap_dia=float(f.ap_dia) * 1.0e3))
    try:
        for j in range(1, int(getattr(f, "mcr", 1))):
            model.planes.append(Plane("image", f.zcr[j] * 1e3, "IM%d" % j))
    except Exception:
        pass
    model.planes.append(Plane("final", f.zia * 1e3, "IMG"))
    model.planes.sort(key=lambda p: p.z)

    # ---- where to look for the meshes -----------------------------------
    dirs = []
    for d in (search_dirs or []):
        if d and d not in dirs:
            dirs.append(d)
    ai = getattr(tracer, "ai", None)
    if ai is not None:
        d = getattr(ai, "dir", "")
        if d and d not in dirs:
            dirs.append(d)
    if dat_path:
        d = os.path.dirname(os.path.abspath(dat_path))
        if d not in dirs:
            dirs.append(d)
    # the field files may sit beside the .DAT while the meshes live one level
    # up (that is how the distributed sample is laid out)
    for d in list(dirs):
        up = os.path.dirname(d)
        if up and up != d and up not in dirs:
            dirs.append(up)
    dirs.append("")

    # ---- magnetic lenses -------------------------------------------------
    mlens = getattr(ai, "mlens", []) if ai is not None else []
    for i in range(1, len(mlens)):
        L = mlens[i]
        lens = _Lens(i, getattr(L, "FileName", "ML%d" % i),
                     L.zlb * 1.0e3, L.scalb or 1.0)

        # axial B(z) extent + peak, for the legend only
        try:
            z0, b0 = L.set_b_to_position()
            zs = [z0[k] * 1.0e3 for k in range(1, L.nb + 1)]
            if zs:
                lens.z_start, lens.z_end = min(zs), max(zs)
            lens.b_peak = max((abs(b0[k]) for k in range(1, L.nb + 1)),
                              default=0.0)
        except Exception:
            pass

        mesh_path = _find_mesh(lens.file, dirs)
        lens.mesh_path = mesh_path
        if mesh_path is None:
            model.notes.append("%s: %s.dat not found" % (lens.stem, lens.stem))
        else:
            try:
                mesh = optics_fem.set_fem_mesh(mesh_path)
            except Exception as exc:                 # pragma: no cover
                mesh = None
                model.notes.append("%s: %s" % (lens.stem, exc))
            if mesh is not None:
                lens.mesh_found = True
                zmin, zmax, rmax = _mesh_shapes(
                    mesh, i, lens.file, L.zlb, lens.scale, lens.shapes)
                if zmin is not None:
                    lens.z_start, lens.z_end = zmin, zmax
                lens.rmax = rmax
        model.lenses.append(lens)

    # ---- schematic box for a lens whose mesh is missing ------------------
    for lens in model.lenses:
        if lens.shapes:
            continue
        z0 = lens.z_start if lens.z_start is not None else lens.zc - 40.0
        z1 = lens.z_end if lens.z_end is not None else lens.zc + 40.0
        r_out = max(20.0, 0.25 * abs(z1 - z0) + 10.0)
        r_in = 0.4 * r_out
        sh = ElementShape("polepiece", lens.index, lens.file,
                          DEFAULT_PALETTE["polepiece"])
        for pts in ([(z0, r_out), (z1, r_out)],
                    [(z0, r_in), (z1, r_in)],
                    [(z0, r_in), (z0, r_out)],
                    [(z1, r_in), (z1, r_out)]):
            sh.add_poly(pts)
        lens.shapes.append(sh)
        lens.rmax = max(lens.rmax, r_out)

    # ---- Set_Max_Column_Radius() ----------------------------------------
    rmax = 0.0
    for lens in model.lenses:
        rmax = max(rmax, lens.rmax)
    if rmax == 0.0:
        rmax = 0.5 * model.span                    # AberGRA.cpp:2547
    model.r_max = rmax

    # ---- electron-beam pencils ------------------------------------------
    # The rays are normalised (the parallel ray starts at r = 1), so the
    # pencil is drawn at a fixed fraction of the plot height.  The real beam
    # is micrometres wide next to a 100 mm bore, so *any* drawing has to
    # exaggerate it - `beam.xmag` reports by how much.
    target = 0.30 * max(model.r_max, 1.0)
    try:
        model.beam = build_beam(tracer, target)
    except Exception as exc:                        # pragma: no cover
        model.beam = None
        model.notes.append("beam trace: %s" % exc)
    return model


# ---------------------------------------------------------------------------
# rendering (shared by the widget and the PNG writer)
# ---------------------------------------------------------------------------
def _fmt(v, nd=2):
    return ("%." + str(nd) + "f") % v


def _nice_step(span, target=8):
    if span <= 0:
        return 1.0
    raw = span / float(max(1, target))
    mag = 10.0 ** math.floor(math.log10(raw))
    for mult in (1.0, 2.0, 2.5, 5.0, 10.0):
        if raw <= mult * mag:
            return mult * mag
    return 10.0 * mag


class ColumnView(object):
    """Plot box + the z/r -> pixel mapping for one rendered picture.

    The widget and the PNG writer both use this, so a mouse coordinate can be
    turned back into millimetres with the very numbers the picture was drawn
    with (that is what makes drag-to-pan and wheel-zoom land where the user
    points).
    """

    def __init__(self, rect, model, show_dims=True, show_legend=True,
                 zoom=1.0, center_z=None, center_r=None):
        mL = 74.0
        mR = 268.0 if show_legend else 24.0
        mT = 34.0
        nlanes = (len([L for L in model.lenses if L.z_start is not None])
                  if show_dims else 0)
        mB = 30.0 + 18.0 * (nlanes + 1)

        self.rect = rect
        self.box = [rect.left() + mL, rect.top() + mT,
                    max(40.0, rect.width() - mL - mR),
                    max(40.0, rect.height() - mT - mB)]
        self.span = model.span if model.span else 1.0
        self.r_max_vis = model.r_max if model.r_max > 0 else 0.5 * self.span
        self.z_obj = model.z_obj
        self.z_img = model.z_img
        self.model = model

        # Set_Column_Scale() + "same scale for r and z": shrink the box (never
        # the data) until 2*r_max fits the width-derived scale.
        bw, bh = self.box[2], self.box[3]
        need_h = 2.0 * self.r_max_vis * (bw / self.span)
        if need_h <= bh:
            self.box[1] += (bh - need_h) * 0.5
            self.box[3] = need_h
        else:
            w2 = self.span * (bh / (2.0 * self.r_max_vis))
            self.box[0] += (bw - w2) * 0.5
            self.box[2] = max(40.0, w2)

        self.zoom = max(1.0, min(2.0e5, float(zoom or 1.0)))
        if center_z is None:
            center_z = model.z_obj + 0.5 * self.span
        if center_r is None:
            center_r = 0.0
        self.center_z = self.clamp_z(center_z)
        self.center_r = self.clamp_r(center_r)

        self.z_scale = (self.box[2] / self.span) * self.zoom
        self.vis_span = self.span / self.zoom
        self.vis_r = self.r_max_vis / self.zoom
        self.vis_z0 = self.center_z - 0.5 * self.vis_span
        self.vis_z1 = self.center_z + 0.5 * self.vis_span

    # -- clamping ----------------------------------------------------------
    def clamp_z(self, z):
        half = 0.5 * self.span / self.zoom
        lo, hi = self.z_obj + half, self.z_img - half
        if lo > hi:                            # zoomed past the whole column
            return 0.5 * (self.z_obj + self.z_img)
        return max(lo, min(hi, float(z)))

    def clamp_r(self, r):
        half = self.r_max_vis / self.zoom
        lo, hi = -self.r_max_vis + half, self.r_max_vis - half
        if lo > hi:
            return 0.0
        return max(lo, min(hi, float(r)))

    # -- mapping -----------------------------------------------------------
    @property
    def cx(self):
        return self.box[0] + 0.5 * self.box[2]

    @property
    def cy(self):
        return self.box[1] + 0.5 * self.box[3]

    def px(self, z):
        return self.cx + (z - self.center_z) * self.z_scale

    def py(self, r):
        return self.cy - (r - self.center_r) * self.z_scale

    def to_z(self, x):
        return self.center_z + (x - self.cx) / self.z_scale

    def to_r(self, y):
        return self.center_r - (y - self.cy) / self.z_scale

    def in_box(self, x, y, pad=0.0):
        return (self.box[0] - pad <= x <= self.box[0] + self.box[2] + pad
                and self.box[1] - pad <= y <= self.box[1] + self.box[3] + pad)


def draw_column(painter, rect, model, palette=None, show_dims=True,
                show_legend=True, title="Column Configuration",
                show_beam=True, zoom=1.0, center_z=None, center_r=None):
    """Paint ``model`` into ``rect`` (a QRectF) with ``painter`` (a QPainter).

    ``zoom`` (>1) magnifies the picture about (``center_z``, ``center_r``).
    The geometry is always drawn at true scale, so the aperture hole (tens of
    micrometres) is invisible at 1x and only opens up when magnified.
    """
    from PyQt6.QtCore import QPointF, QRectF, Qt
    from PyQt6.QtGui import QBrush, QColor, QFont, QFontMetricsF, QPen

    pal = dict(DEFAULT_PALETTE)
    if palette:
        pal.update(palette)

    painter.save()
    painter.setRenderHint(painter.RenderHint.Antialiasing, True)

    # ---- canvas + fonts -------------------------------------------------
    base = QFont("DejaVu Sans Mono")
    base.setStyleHint(QFont.StyleHint.TypeWriter)
    fs = max(7.0, min(13.0, rect.height() / 46.0))
    base.setPixelSize(int(round(fs)))
    small = QFont(base)
    small.setPixelSize(max(6, int(round(fs * 0.86))))
    painter.setFont(base)
    fm = QFontMetricsF(base)
    fms = QFontMetricsF(small)
    ch_h = fm.height()

    painter.fillRect(rect, QColor(pal["bg"]))

    # ---- margins --------------------------------------------------------
    view = ColumnView(rect, model, show_dims=show_dims,
                      show_legend=show_legend, zoom=zoom,
                      center_z=center_z, center_r=center_r)
    _b = view.box
    box = QRectF(_b[0], _b[1], _b[2], _b[3])
    span = view.span
    r_max_vis = view.r_max_vis
    zoom = view.zoom
    z_scale = view.z_scale
    vis_span = view.vis_span
    vis_r = view.vis_r
    vis_z0 = view.vis_z0
    vis_z1 = view.vis_z1
    center_z = view.center_z
    center_r = view.center_r
    px = view.px
    py = view.py

    # ---- plot frame + grid ---------------------------------------------
    painter.setPen(QPen(QColor(pal["frame"]), 1.0))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawRect(box)

    # Everything from here on is clipped to the box: at high zoom the lens
    # outlines are far bigger than the window and must not spill over the
    # labels of the neighbouring plot.
    painter.save()
    painter.setClipRect(box)

    step = _nice_step(vis_span, 8)
    painter.setPen(QPen(QColor(pal["grid"]), 0.9,
                        Qt.PenStyle.DotLine))
    zt = math.ceil(vis_z0 / step) * step
    while zt <= vis_z1 + 1e-9:
        painter.drawLine(QPointF(px(zt), box.top()),
                         QPointF(px(zt), box.bottom()))
        zt += step

    # optical axis
    painter.setPen(QPen(QColor(pal["axis"]), 1.0))
    painter.drawLine(QPointF(box.left(), py(0.0)),
                     QPointF(box.right(), py(0.0)))

    # ---- axis cross-section of the lenses (B(z) trace) ------------------
    # a light grey silhouette of each lens bore makes the "system" readable
    painter.setPen(QPen(QColor(pal["polepiece"]), 2.0))
    for L, s in model.all_shapes():
        colour = QColor(pal["coil"] if s.kind == "coil" else pal["polepiece"])
        painter.setPen(QPen(colour, 2.0))
        for pts in s.polys:
            for sign in (1.0, -1.0):
                poly = [QPointF(px(z), py(r * sign)) for z, r in pts]
                painter.drawPolyline(poly)

    # ---- electron-beam trajectories (Plot_Pencil_Rays) -------------------
    # Drawn on top of the lens outlines so the pencil stays readable.  The
    # original 2005 program draws these in a separate "ray" panel; here they
    # are overlaid on the column so the beam is seen inside the lens bore.
    #
    # The rays are normalised, so at 1x the pencil is exaggerated to be
    # visible next to a 100 mm bore.  As the view is magnified that boost is
    # blended away and the pencil converges on its true size - the size the
    # aperture actually clips it to - so the 30 um hole is not buried under a
    # 30 mm wide band.
    if show_beam and getattr(model, "beam", None):
        beam = model.beam
        ap = model.plane("aperture")
        s_true = 0.0
        if ap is not None and getattr(ap, "ap_dia", 0.0) > 0.0:
            s_true = beam.physical_scale(ap.ap_dia, ap.z)
        if s_true > 0.0:
            beam_eff = s_true + (beam.scale - s_true) / (zoom * zoom)
        else:
            beam_eff = beam.scale / zoom
        for key, pts in beam.polys:
            if len(pts) < 2:
                continue
            colour = QColor(pal.get(key, pal["ray_marg"]))
            pen = QPen(colour, 1.15)
            if key == "ray_edge":
                pen.setStyle(Qt.PenStyle.DashLine)
            painter.setPen(pen)
            painter.drawPolyline(
                [QPointF(px(z), py(r * beam_eff)) for z, r in pts])

    # ---- planes ---------------------------------------------------------
    for pl in model.planes:
        x = px(pl.z)
        if pl.kind == "aperture":
            # Draw_Inter_Image_And_Aperture_Plane(): the original marks the
            # plane with two short dashes at the top and bottom of the box.
            # It never draws the hole itself.  We draw the plane line and,
            # at true scale, the real hole: a gap of ap_dia across the axis.
            # At 1x the gap is a fraction of a pixel (30 um next to a 200 mm
            # picture), so it only becomes visible when the view is magnified.
            painter.setPen(QPen(QColor(pal["aperture"]), 1.3))
            for y0, sgn in ((box.top(), 1.0), (box.bottom(), -1.0)):
                painter.drawLine(QPointF(x, y0), QPointF(x, y0 + sgn * 14.0))

            dia = float(getattr(pl, "ap_dia", 0.0) or 0.0)      # mm
            half = 0.5 * dia
            gap_px = half * z_scale                             # screen px
            faint = QColor(pal["aperture"])

            if gap_px >= 0.75:
                # magnified enough: draw the iris as two blades that stop at
                # the true hole edge, so the 30 um gap is measurable on screen
                y_in = py(half)          # lower edge of the hole (r = +dia/2)
                y_out = py(-half)        # upper edge of the hole (r = -dia/2)
                painter.setPen(QPen(QColor(pal["aperture"]), 1.6))
                if y_in > box.top():
                    painter.drawLine(QPointF(x, box.top()), QPointF(x, y_in))
                if y_out < box.bottom():
                    painter.drawLine(QPointF(x, y_out), QPointF(x, box.bottom()))
                # the hole mouths, drawn as short ticks on the axis
                painter.setPen(QPen(QColor(pal["aperture"]), 1.0))
                painter.drawLine(QPointF(x - 3.0, y_in), QPointF(x + 3.0, y_in))
                painter.drawLine(QPointF(x - 3.0, y_out), QPointF(x + 3.0, y_out))
            else:
                # true scale, sub-pixel hole: the plane line is all that can be
                # drawn.  A dotted line marks where the (invisible) hole is.
                faint.setAlpha(90)
                painter.setPen(QPen(faint, 1.0, Qt.PenStyle.DotLine))
                painter.drawLine(QPointF(x, box.top() + 14.0),
                                 QPointF(x, box.bottom() - 14.0))
                painter.setPen(QPen(QColor(pal["aperture"]), 2.0))
                painter.drawLine(QPointF(x - 4.0, py(0.0)),
                                 QPointF(x + 4.0, py(0.0)))
        elif pl.kind in ("image", "final"):
            painter.setPen(QPen(QColor(pal["image"]), 1.0,
                                Qt.PenStyle.DashLine))
            painter.drawLine(QPointF(x, box.top()), QPointF(x, box.bottom()))
        else:
            painter.setPen(QPen(QColor(pal["frame"]), 1.2,
                                Qt.PenStyle.DashDotLine))
            painter.drawLine(QPointF(x, box.top()), QPointF(x, box.bottom()))

    # ---- lens labels (ML1 / ML2), like the screenshot --------------------
    # the box clip ends here: everything below (axis labels, dimension lanes,
    # legend, caption) is drawn in the margins, outside the box
    painter.restore()

    painter.setFont(small)
    painter.setPen(QPen(QColor(pal["text"])))
    for L in model.lenses:
        if L.z_start is None:
            continue
        xc = px(0.5 * (L.z_start + L.z_end))
        rt = min(L.rmax, r_max_vis)
        yt = py(rt) - 6.0
        if yt < box.top() + fms.height():
            yt = box.top() + fms.height()
        tag = "ML%d" % L.index
        tw = fms.horizontalAdvance(tag)
        if xc + tw < box.left() or xc - tw > box.right():
            continue                    # lens is outside the magnified window
        xc = max(box.left() + tw * 0.5 + 1.0,
                 min(xc, box.right() - tw * 0.5 - 1.0))
        painter.drawText(QPointF(xc - tw / 2.0, yt), tag)

    # ---- r axis labels (Write_Column_Text) ------------------------------
    painter.setFont(small)
    painter.setPen(QPen(QColor(pal["text"])))
    r_top = min(r_max_vis, center_r + vis_r)
    r_bot = max(-r_max_vis, center_r - vis_r)
    painter.drawText(QPointF(box.left() - fms.horizontalAdvance(_fmt(r_top)) - 6.0,
                             py(r_top * 0.92)), _fmt(r_top))
    painter.drawText(QPointF(box.left() - fms.horizontalAdvance(_fmt(r_bot)) - 6.0,
                             py(r_bot * 0.92) + fms.height()), _fmt(r_bot))
    painter.drawText(QPointF(box.left() - fms.horizontalAdvance("r(mm)") - 6.0,
                             py(0.0) - 4.0), "r(mm)")

    # ---- z axis labels (Write_Column_Text) ------------------------------
    yl = box.bottom() + fms.height()
    painter.setPen(QPen(QColor(pal["text"])))
    painter.drawText(QPointF(px(vis_z0) - fms.horizontalAdvance(_fmt(vis_z0)) / 2.0,
                             yl), _fmt(vis_z0))
    painter.drawText(QPointF(px(vis_z1) - fms.horizontalAdvance(_fmt(vis_z1)) / 2.0,
                             yl), _fmt(vis_z1))
    painter.drawText(QPointF(box.center().x() - fms.horizontalAdvance("z(mm)") / 2.0,
                             yl), "z(mm)")
    # intermediate ticks
    painter.setPen(QPen(QColor(pal["tick"]), 0.9))
    zt = math.ceil(vis_z0 / step) * step
    while zt <= vis_z1 + 1e-9:
        x = px(zt)
        painter.drawLine(QPointF(x, box.bottom()), QPointF(x, box.bottom() + 3.0))
        painter.drawLine(QPointF(x, box.top() - 3.0), QPointF(x, box.top()))
        zt += step

    # ---- dimension lanes (길이) ------------------------------------------
    if show_dims:
        painter.setFont(small)
        lane = 0
        arrow = 3.0

        def dim_line(x0, x1, y, text, colour):
            # Clip the lane to the visible window.  When magnified, an
            # element is usually *outside* the window, and a lane drawn at
            # its real (off-screen) x would run past the frame with its
            # label invisible - so only draw the part that is on screen.
            xa, xb = min(x0, x1), max(x0, x1)
            if xb <= box.left() or xa >= box.right():
                return                  # completely outside the magnified window
            if xa < box.left() and xb > box.right():
                return                  # spans the whole window: a full-width
                                        # line here would mean nothing
            ca = max(xa, box.left())
            cb = min(xb, box.right())
            painter.setPen(QPen(QColor(colour), 0.9))
            painter.drawLine(QPointF(ca, y), QPointF(cb, y))
            for xx, sgn in ((x0, 1.0), (x1, -1.0)):
                if not (box.left() - 0.5 <= xx <= box.right() + 0.5):
                    continue                # that end is off screen
                painter.drawLine(QPointF(xx, y - arrow),
                                 QPointF(xx, y + arrow))
                painter.drawLine(QPointF(xx, y),
                                 QPointF(xx + sgn * 5.0, y - 2.4))
                painter.drawLine(QPointF(xx, y),
                                 QPointF(xx + sgn * 5.0, y + 2.4))
            tw = fms.horizontalAdvance(text)
            xt = 0.5 * (ca + cb) - tw / 2.0
            xt = max(box.left() + 2.0, min(xt, box.right() - tw - 2.0))
            painter.fillRect(QRectF(xt - 2.0, y - fms.height() + 1.0,
                                    tw + 4.0, fms.height()),
                             QBrush(QColor(pal["bg"])))
            painter.drawText(QPointF(xt, y - 3.0), text)

        y0 = box.bottom() + 17.0 + fms.height()
        # per-lens length
        for L in model.lenses:
            if L.z_start is None:
                continue
            lane += 1
            y = y0 + (lane - 1) * 17.0
            dim_line(px(L.z_start), px(L.z_end), y,
                     "%s  L = %s mm" % ("ML%d" % L.index,
                                        _fmt(L.z_end - L.z_start)),
                     pal["dim"])
        # overall system length
        lane += 1
        y = y0 + (lane - 1) * 17.0
        dim_line(px(model.z_obj), px(model.z_img), y,
                 "OBJ -> IMG  %s mm" % _fmt(span), pal["dim"])

    # ---- plane labels ---------------------------------------------------
    painter.setFont(small)
    painter.setPen(QPen(QColor(pal["text"]), 1.0))
    prev_right = -1e9
    for pl in model.planes:
        x = px(pl.z)
        txt = pl.label
        if pl.value:
            txt += " " + pl.value
        w = fms.horizontalAdvance(txt)
        if x < box.left() - w or x > box.right() + w:
            continue                    # plane is outside the magnified window
        xt = x - w / 2.0
        xt = max(box.left() + 1.0, min(xt, box.right() - w - 1.0))
        yt = box.top() - 6.0
        painter.fillRect(QRectF(xt - 1.5, yt - fms.height() + 1.5,
                                w + 3.0, fms.height()),
                         QBrush(QColor(pal["bg"])))
        painter.drawText(QPointF(xt, yt), txt)

    # ---- legend ---------------------------------------------------------
    if show_legend:
        x0 = box.right() + 16.0
        avail = rect.right() - x0 - 4.0
        y = rect.top() + ch_h * 0.95

        def put(text, font=None, colour=None, dy=1.25):
            nonlocal y
            painter.setFont(font or small)
            painter.setPen(QPen(QColor(colour or pal["text"])))
            t = text
            while t and fms.horizontalAdvance(t) > avail:
                t = t[:-1]
            painter.drawText(QPointF(x0, y), t)
            y += fms.height() * dy

        painter.setFont(base)
        painter.setPen(QPen(QColor(pal["text"])))
        painter.drawText(QPointF(x0, y), "SYSTEM")
        y += ch_h * 1.35

        put("object z  %+9.2f mm" % model.z_obj)
        put("image  z  %+9.2f mm" % model.z_img)
        put("length L  %9.2f mm" % span)
        ap = model.plane("aperture")
        if ap is not None:
            put("aperture  %+9.2f mm" % ap.z)
            if ap.value:
                put("          %s" % ap.value)
        y += fms.height() * 0.45

        for line in model.summary_lines():
            if y > rect.bottom() - fms.height() * 1.3:
                break
            put(line, dy=1.2)

        if model.notes:
            y += fms.height() * 0.3
            for n in model.notes[:3]:
                if y > rect.bottom() - fms.height():
                    break
                put(n, colour=pal["dim"], dy=1.15)

    # ---- caption --------------------------------------------------------
    painter.setFont(base)
    painter.setPen(QPen(QColor(pal["text"])))
    cap = title
    if model.title:
        cap += "   -   " + model.title
    painter.drawText(QPointF(rect.left() + 10.0,
                             rect.top() + ch_h * 0.95), cap)

    painter.restore()


# ---------------------------------------------------------------------------
# PNG writer (head-less: QT_QPA_PLATFORM=offscreen)
# ---------------------------------------------------------------------------
def render_png(model, path, width=1700, height=820, palette=None,
               show_dims=True, show_legend=True, title="Column Configuration",
               show_beam=True, zoom=1.0, center_z=None, center_r=None):
    """Write ``model`` to ``path`` as a PNG and return ``path``."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtCore import QRectF
    from PyQt6.QtGui import QColor, QGuiApplication, QImage, QPainter

    app = QGuiApplication.instance()
    if app is None:
        app = QGuiApplication([])

    pal = dict(DEFAULT_PALETTE)
    if palette:
        pal.update(palette)

    img = QImage(int(width), int(height), QImage.Format.Format_RGB32)
    img.fill(QColor(pal["bg"]))
    p = QPainter(img)
    try:
        draw_column(p, QRectF(0, 0, width, height), model, pal,
                    show_dims=show_dims, show_legend=show_legend,
                    title=title, show_beam=show_beam,
                    zoom=zoom, center_z=center_z, center_r=center_r)
    finally:
        p.end()
    if not img.save(path):
        raise IOError("could not write %s" % path)
    return path


# ---------------------------------------------------------------------------
# Qt widget
# ---------------------------------------------------------------------------
try:                                    # pragma: no cover - import guarded
    from PyQt6.QtWidgets import QSizePolicy, QWidget
    from PyQt6.QtCore import Qt, pyqtSignal

    class ColumnDiagram(QWidget):
        """Live "Column Configuration" panel.

        Everything is drawn at true scale, so the picture has to be magnified
        and then *moved* to look at a detail such as the aperture hole.  The
        view is therefore (``zoom``, ``center_z``, ``center_r``) and can be
        driven four ways:

        * toolbar buttons in the GUI (``zoom_in``/``zoom_out``/``pan_*``)
        * drag with the left button      - grab the picture and slide it
        * mouse wheel                    - zoom about the point under the cursor
        * arrow keys (+ - 0 A)           - pan / zoom with the keyboard

        ``viewChanged`` fires whenever any of those moves the view, so an
        external readout can follow it.
        """

        viewChanged = pyqtSignal()

        def __init__(self, parent=None):
            super().__init__(parent)
            self.setMinimumSize(520, 260)
            self.setSizePolicy(QSizePolicy.Policy.Expanding,
                               QSizePolicy.Policy.Expanding)
            self.model = None
            self.show_beam = True      # toggled by the "Beam trace" check box
            self.zoom = 1.0            # magnification about the view centre
            self.center_z = None       # mm; None = middle of the column
            self.center_r = 0.0        # mm
            self._drag_from = None     # (x, y, center_z, center_r)
            self._panning = False
            self.setMouseTracking(True)
            self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)   # keys need it

        def set_model(self, model):
            self.model = model
            self.update()
            self.viewChanged.emit()

        def set_show_beam(self, on):
            self.show_beam = bool(on)
            self.update()

        def has_beam(self):
            return bool(getattr(self.model, "beam", None))

        # -- the box the picture was drawn in --------------------------------
        def view(self):
            """The :class:`ColumnView` for the current widget size."""
            from PyQt6.QtCore import QRectF
            if self.model is None:
                return None
            return ColumnView(QRectF(0, 0, self.width(), self.height()),
                              self.model, show_dims=True, show_legend=True,
                              zoom=self.zoom, center_z=self.center_z,
                              center_r=self.center_r)

        def _clamped(self, zoom, cz, cr):
            """Clamp the new view centre to the model (keeps it on screen)."""
            v = self.view()
            if v is None:
                return cz, cr
            z = max(1.0, min(2.0e5, float(zoom or 1.0)))
            v.zoom = z
            return v.clamp_z(cz), v.clamp_r(cr)

        # -- magnification ---------------------------------------------------
        def set_zoom(self, zoom, center_z=None, center_r=None):
            """Set the magnification (1x = true scale), keeping the centre valid."""
            z = max(1.0, min(2.0e5, float(zoom or 1.0)))
            cz = self.center_z if center_z is None else float(center_z)
            cr = self.center_r if center_r is None else float(center_r)
            if self.model is not None:
                if cz is None:
                    cz = self.model.z_obj + 0.5 * self.model.span
                cz, cr = self._clamped(z, cz, cr)
            self.zoom = z
            self.center_z = cz
            self.center_r = cr
            self.update()
            self.viewChanged.emit()
            return self.zoom

        def zoom_in(self):
            return self.set_zoom(self.zoom * 2.0)

        def zoom_out(self):
            return self.set_zoom(self.zoom / 2.0)

        def reset_zoom(self):
            self.center_z = None
            self.center_r = 0.0
            return self.set_zoom(1.0)

        def focus_aperture(self, zoom=None):
            """Magnify about the aperture plane so the hole is visible."""
            ap = None
            if self.model is not None:
                ap = self.model.plane("aperture")
            if ap is None:
                return self.set_zoom(zoom or max(self.zoom, 1.0) * 2.0)
            # 200x is where a 30 um hole becomes ~6 px; go bigger if already
            # zoomed further in so the button never zooms *out* unexpectedly.
            target = max(float(zoom or 200.0), self.zoom if self.zoom >= 200.0
                         else 0.0)
            return self.set_zoom(target, ap.z, 0.0)

        def zoom_at(self, factor, x, y):
            """Zoom about the model point under the cursor at (x, y)."""
            v = self.view()
            if v is None:
                return self.set_zoom(self.zoom * factor)
            z_want = max(1.0, min(2.0e5, self.zoom * factor))
            # keep the mm point under the cursor pinned to the same pixel
            mz, mr = v.to_z(x), v.to_r(y)
            v2 = self.view()
            v2.zoom = z_want
            v2.z_scale = (v2.box[2] / v2.span) * z_want
            v2.vis_span = v2.span / z_want
            v2.vis_r = v2.r_max_vis / z_want
            # new centre so that (mz, mr) lands back on (x, y)
            cz = mz - (x - v2.cx) / v2.z_scale
            cr = mr + (y - v2.cy) / v2.z_scale
            return self.set_zoom(z_want, cz, cr)

        def pan_by_pixels(self, dx, dy):
            """Shift the view by a pixel offset (drag)."""
            if self.zoom <= 1.0:
                return False
            v = self.view()
            if v is None:
                return False
            cz = (self.center_z if self.center_z is not None
                  else self.model.z_obj + 0.5 * self.model.span)
            cz = cz - dx / v.z_scale
            cr = self.center_r + dy / v.z_scale
            return self.set_zoom(self.zoom, cz, cr) is not None

        def pan_to(self, center_z=None, center_r=None):
            return self.set_zoom(self.zoom, center_z, center_r)

        def visible_span(self):
            """(z0, z1) currently shown, in mm."""
            m = self.model
            if m is None or m.span <= 0:
                return (0.0, 0.0)
            span = m.span / self.zoom
            c = (m.z_obj + 0.5 * m.span) if self.center_z is None \
                else self.center_z
            return (c - 0.5 * span, c + 0.5 * span)

        # -- mouse / wheel / keyboard ----------------------------------------
        def mousePressEvent(self, ev):
            if self.model is None:
                return
            if ev.button() == Qt.MouseButton.LeftButton and self.zoom > 1.0:
                v = self.view()
                if v is not None and v.in_box(ev.position().x(),
                                              ev.position().y(), pad=40.0):
                    self._drag_from = (ev.position().x(), ev.position().y())
                    self._panning = True
                    self.setCursor(Qt.CursorShape.ClosedHandCursor)
                    ev.accept()
                    return
            super().mousePressEvent(ev)

        def mouseMoveEvent(self, ev):
            if self._panning and self._drag_from is not None:
                x0, y0 = self._drag_from
                x1, y1 = ev.position().x(), ev.position().y()
                self.pan_by_pixels(x1 - x0, y1 - y0)
                self._drag_from = (x1, y1)
                ev.accept()
                return
            # hover hint: the plot can be dragged once magnified
            if self.model is not None and self.zoom > 1.0:
                v = self.view()
                if v is not None and v.in_box(ev.position().x(),
                                              ev.position().y(), pad=40.0):
                    self.setCursor(Qt.CursorShape.OpenHandCursor)
                else:
                    self.unsetCursor()
            super().mouseMoveEvent(ev)

        def mouseReleaseEvent(self, ev):
            if self._panning:
                self._panning = False
                self._drag_from = None
                self.unsetCursor()
                ev.accept()
                return
            super().mouseReleaseEvent(ev)

        def mouseDoubleClickEvent(self, ev):
            """Double click: jump to x1 (whole column)."""
            if self.model is not None:
                self.reset_zoom()
                ev.accept()
                return
            super().mouseDoubleClickEvent(ev)

        def wheelEvent(self, ev):
            if self.model is None:
                return
            delta = ev.angleDelta().y()
            if delta == 0:
                return
            factor = 1.25 if delta > 0 else 1.0 / 1.25
            self.zoom_at(factor, ev.position().x(), ev.position().y())
            ev.accept()

        def keyPressEvent(self, ev):
            k = ev.key()
            if self.model is None:
                return super().keyPressEvent(ev)
            if k in (Qt.Key.Key_Plus, Qt.Key.Key_Equal):
                self.zoom_in()
            elif k in (Qt.Key.Key_Minus, Qt.Key.Key_Underscore):
                self.zoom_out()
            elif k == Qt.Key.Key_0:
                self.reset_zoom()
            elif k == Qt.Key.Key_A:
                self.focus_aperture()
            elif k == Qt.Key.Key_Left:
                self.pan_step(-1, 0)
            elif k == Qt.Key.Key_Right:
                self.pan_step(+1, 0)
            elif k == Qt.Key.Key_Up:
                self.pan_step(0, +1)
            elif k == Qt.Key.Key_Down:
                self.pan_step(0, -1)
            else:
                return super().keyPressEvent(ev)
            ev.accept()

        def pan_step(self, dz, dr):
            """Arrow keys: move the view by 8% of what is visible."""
            if self.zoom <= 1.0:
                return False
            z0, z1 = self.visible_span()
            cz = (self.center_z if self.center_z is not None
                  else self.model.z_obj + 0.5 * self.model.span)
            cz += dz * 0.08 * (z1 - z0)
            cr = self.center_r + dr * 0.08 * (2.0 * self.model.r_max
                                              / self.zoom)
            return self.set_zoom(self.zoom, cz, cr) is not None

        def paintEvent(self, ev):
            from PyQt6.QtCore import QRectF
            from PyQt6.QtGui import QFont, QPainter
            p = QPainter(self)
            try:
                if self.model is None:
                    p.fillRect(self.rect(), QColor(DEFAULT_PALETTE["bg"]))
                    p.setPen(QColor(120, 132, 155))
                    p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                               "run a column calculation to see the column")
                    return
                draw_column(p, QRectF(0, 0, self.width(), self.height()),
                            self.model, show_beam=self.show_beam,
                            zoom=self.zoom, center_z=self.center_z,
                            center_r=self.center_r)
                # magnification badge (only when zoomed): a small pill in the
                # bottom-left corner, clear of the caption and the axis labels,
                # so the user can always see where the magnified window is.
                if self.zoom > 1.0001:
                    z0, z1 = self.visible_span()
                    txt = ("zoom x%.0f   z %.3f .. %.3f mm   r %+.4f mm"
                           % (self.zoom, z0, z1, self.center_r))
                    p.setFont(QFont("DejaVu Sans Mono", 8))
                    fmx = p.fontMetrics()
                    tw = fmx.horizontalAdvance(txt)
                    th = fmx.height()
                    by = self.height() - th - 8.0
                    p.setPen(Qt.PenStyle.NoPen)
                    p.setBrush(QColor(255, 255, 225, 235))
                    p.drawRoundedRect(QRectF(6.0, by, tw + 12.0, th + 4.0),
                                      3, 3)
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.setPen(QColor(110, 90, 0))
                    p.drawText(QRectF(12.0, by, tw + 6.0, th + 4.0),
                               Qt.AlignmentFlag.AlignVCenter
                               | Qt.AlignmentFlag.AlignLeft, txt)
            finally:
                p.end()

    from PyQt6.QtGui import QColor
except Exception:                       # pragma: no cover
    ColumnDiagram = None
    QColor = None


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print(__doc__)
        return 2
    dat = argv[0]
    out = argv[1] if len(argv) > 1 else "column.png"
    w = int(argv[2]) if len(argv) > 2 else 1700
    h = int(argv[3]) if len(argv) > 3 else 820

    import optics_trace
    tr = optics_trace.trace(dat)
    model = build_model(tr, dat)
    render_png(model, out, w, h)

    print("wrote %s (%dx%d)" % (out, w, h))
    print("  object  z = %+8.2f mm" % model.z_obj)
    print("  image   z = %+8.2f mm" % model.z_img)
    print("  length    = %8.2f mm" % model.span)
    print("  r max     = %8.2f mm" % model.r_max)
    for L in model.lenses:
        if L.z_start is None:
            print("  ML%d %-10s (mesh not found)" % (L.index, L.stem))
        else:
            print("  ML%d %-10s z %+9.2f .. %+9.2f  (L = %7.2f mm, "
                  "r max %6.2f mm, |B|max %7.4f T)"
                  % (L.index, L.stem, L.z_start, L.z_end,
                     L.z_end - L.z_start, L.rmax, L.b_peak))
    for n in model.notes:
        print("  note:", n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
