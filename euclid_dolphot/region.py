"""Sky regions covered by patches: ``disk``, ``box``, ``strip`` (great-circle strip) and ``polygon``.

The config block ``region:`` picks one kind. ``disk`` and ``box`` behave exactly as before (patches.py, frames.py keep
their original code paths for them); ``strip`` and ``polygon`` are for large, elongated areas such as stellar streams.

strip  A band along a great circle. Coordinates (phi1, phi2) [deg]: phi1 along the great circle, phi2 perpendicular to
       it, origin at ``centre``. Either
         centre: {ra, dec}  (default: the config's top-level centre)   pa_deg: position angle of the +phi1 direction at
         the centre (east of north)   phi1: [min, max]   phi2: [min, max]
       or
         endpoints: [[ra1, dec1], [ra2, dec2]]   half_width_deg: w     (phi1 runs from endpoint 1 to endpoint 2, centre =
         great-circle midpoint, phi2 = [-w, w]; ``phi1`` / ``phi2`` may still be given to override the ranges).
       ``step_arcmin`` (default 0.5) sets the sampling grid used to find the owning patches; ``require_vis_coverage``
       as for disks. Sign convention: phi2 > 0 is to the left of the +phi1 direction (towards the pole n = c x e, with c
       the centre unit vector and e the unit tangent at PA).
polygon  ``vertices: [[ra, dec], ...]`` (>= 3, any orientation), tested in the gnomonic plane about ``centre`` (exact
       for great-circle edges); ``step_arcmin`` sampling; ``require_vis_coverage``.

Every region provides ``sample()`` (sky points + coverage mask, for the patch layout), ``contains(ra, dec, pad_deg)``
(stage-A chip filter, frame selection) and ``outer_radius_deg()`` (TAP cone, MER rows).
"""
from __future__ import annotations

import numpy as np
from matplotlib.path import Path

DEFAULT_STEP_ARCMIN = 0.5


def _unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def _radec(v):
    v = np.asarray(v, float)
    v = v / np.linalg.norm(v, axis=-1, keepdims=True)
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1)))


class GreatCircleFrame:
    """(phi1, phi2) frame: origin at (ra0, dec0), +phi1 towards position angle ``pa_deg`` (east of north)."""

    def __init__(self, ra0, dec0, pa_deg):
        self.ra0, self.dec0, self.pa = float(ra0), float(dec0), float(pa_deg)
        a, d, p = np.radians(ra0), np.radians(dec0), np.radians(pa_deg)
        self.c = _unit(ra0, dec0)
        north = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
        east = np.array([-np.sin(a), np.cos(a), 0.0])
        self.e = np.sin(p) * east + np.cos(p) * north      # unit tangent at PA
        self.n = np.cross(self.c, self.e)                   # pole of the great circle

    def to_phi(self, ra, dec):
        v = _unit(np.asarray(ra, float), np.asarray(dec, float))
        phi1 = np.degrees(np.arctan2(v @ self.e, v @ self.c))
        phi2 = np.degrees(np.arcsin(np.clip(v @ self.n, -1, 1)))
        return phi1, phi2

    def to_radec(self, phi1, phi2):
        p1, p2 = np.radians(np.asarray(phi1, float)), np.radians(np.asarray(phi2, float))
        v = (np.cos(p2)[..., None] * (np.cos(p1)[..., None] * self.c + np.sin(p1)[..., None] * self.e)
             + np.sin(p2)[..., None] * self.n)
        return _radec(v)

    @classmethod
    def from_endpoints(cls, ra1, dec1, ra2, dec2):
        """Frame whose phi1 axis runs from point 1 to point 2; returns (frame, half separation [deg])."""
        v1, v2 = _unit(ra1, dec1), _unit(ra2, dec2)
        mid = v1 + v2
        ra0, dec0 = _radec(mid)
        # PA at the midpoint towards point 2
        a, d = np.radians(ra0), np.radians(dec0)
        north = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
        east = np.array([-np.sin(a), np.cos(a), 0.0])
        t = v2 - v1
        pa = np.degrees(np.arctan2(t @ east, t @ north))
        half = np.degrees(np.arccos(np.clip(v1 @ v2, -1, 1))) / 2
        return cls(float(ra0), float(dec0), float(pa)), float(half)


class Region:
    kind = None

    def __init__(self, rg, ra0, dec0):
        self.rg, self.ra0, self.dec0 = rg, float(ra0), float(dec0)

    def sample(self, frames=None):
        raise NotImplementedError

    def contains(self, ra, dec, pad_deg=0.0):
        raise NotImplementedError

    def outer_radius_deg(self):
        raise NotImplementedError

    def area_deg2(self):
        raise NotImplementedError

    def _coverage(self, ra, dec, frames):
        """Mask of points inside any VIS footprint (``require_vis_coverage``)."""
        from .frames import parse_stc, tangent
        x, y = tangent(ra, dec, self.ra0, self.dec0)
        cov = np.zeros(len(x), bool)
        for s in frames[frames.instrument_name == "VIS"].stc_s:
            vx, vy = tangent(*parse_stc(s).T, self.ra0, self.dec0)
            cov |= Path(np.c_[vx, vy]).contains_points(np.c_[x, y])
        return cov


class StripRegion(Region):
    kind = "strip"

    def __init__(self, rg, ra0, dec0):
        if rg.get("endpoints"):
            (r1, d1), (r2, d2) = rg["endpoints"]
            self.frame, half = GreatCircleFrame.from_endpoints(r1, d1, r2, d2)
            w = float(rg.get("half_width_deg", 0.5))
            self.phi1 = tuple(map(float, rg.get("phi1", (-half, half))))
            self.phi2 = tuple(map(float, rg.get("phi2", (-w, w))))
        else:
            c = rg.get("centre") or {"ra": ra0, "dec": dec0}
            self.frame = GreatCircleFrame(c["ra"], c["dec"], rg["pa_deg"])
            self.phi1 = tuple(map(float, rg["phi1"]))
            self.phi2 = tuple(map(float, rg["phi2"]))
        super().__init__(rg, ra0, dec0)
        if not (self.phi1[0] < self.phi1[1] and self.phi2[0] < self.phi2[1]):
            raise ValueError(f"strip: phi1 {self.phi1} and phi2 {self.phi2} must be [min, max]")

    def grid(self, step_arcmin=None):
        s = (step_arcmin or float(self.rg.get("step_arcmin", DEFAULT_STEP_ARCMIN))) / 60
        n1 = max(2, int(np.ceil((self.phi1[1] - self.phi1[0]) / s)) + 1)
        n2 = max(2, int(np.ceil((self.phi2[1] - self.phi2[0]) / s)) + 1)
        p1, p2 = np.meshgrid(np.linspace(*self.phi1, n1), np.linspace(*self.phi2, n2))
        return self.frame.to_radec(p1.ravel(), p2.ravel())

    def sample(self, frames=None):
        ra, dec = self.grid()
        cov = self._coverage(ra, dec, frames) if self.rg.get("require_vis_coverage") and frames is not None else \
            np.ones(len(ra), bool)
        return ra, dec, cov

    def contains(self, ra, dec, pad_deg=0.0):
        p1, p2 = self.frame.to_phi(ra, dec)
        return ((p1 >= self.phi1[0] - pad_deg) & (p1 <= self.phi1[1] + pad_deg)
                & (p2 >= self.phi2[0] - pad_deg) & (p2 <= self.phi2[1] + pad_deg))

    def outer_radius_deg(self):
        """Largest distance of the strip from the config centre (corners and edge midpoints)."""
        p1 = np.r_[self.phi1, self.phi1, 0.5 * sum(self.phi1), 0.5 * sum(self.phi1)]
        p2 = np.r_[self.phi2[0], self.phi2[0], self.phi2[1], self.phi2[1], self.phi2]
        p1 = np.r_[self.phi1[0], self.phi1[1], self.phi1[0], self.phi1[1], p1[4:]]
        ra, dec = self.frame.to_radec(p1, p2)
        return float(_sep(ra, dec, self.ra0, self.dec0).max())

    def area_deg2(self):
        a = np.radians(self.phi2)
        return float((self.phi1[1] - self.phi1[0]) * np.degrees(np.sin(a[1]) - np.sin(a[0])))


class PolygonRegion(Region):
    kind = "polygon"

    def __init__(self, rg, ra0, dec0):
        super().__init__(rg, ra0, dec0)
        v = np.asarray(rg["vertices"], float)
        if v.ndim != 2 or len(v) < 3:
            raise ValueError("polygon: vertices must be a list of >= 3 [ra, dec] pairs")
        from .frames import tangent
        self.vx, self.vy = tangent(v[:, 0], v[:, 1], self.ra0, self.dec0)     # arcsec
        self.path = Path(np.c_[self.vx, self.vy])
        self.vertices = v

    def _xy(self, ra, dec):
        from .frames import tangent
        return tangent(np.asarray(ra, float), np.asarray(dec, float), self.ra0, self.dec0)

    def sample(self, frames=None):
        s = float(self.rg.get("step_arcmin", DEFAULT_STEP_ARCMIN)) * 60
        gx, gy = np.meshgrid(np.arange(self.vx.min(), self.vx.max() + s, s), np.arange(self.vy.min(), self.vy.max() + s, s))
        gx, gy = gx.ravel(), gy.ravel()
        ins = self.path.contains_points(np.c_[gx, gy])
        ra, dec = _untangent(gx[ins], gy[ins], self.ra0, self.dec0)
        cov = self._coverage(ra, dec, frames) if self.rg.get("require_vis_coverage") and frames is not None else \
            np.ones(len(ra), bool)
        return ra, dec, cov

    def contains(self, ra, dec, pad_deg=0.0):
        x, y = self._xy(ra, dec)
        pts = np.c_[np.atleast_1d(x), np.atleast_1d(y)]
        ins = self.path.contains_points(pts)
        if pad_deg:       # or within pad of an edge (point-to-segment distance in the tangent plane)
            a = np.c_[self.vx, self.vy]
            b = np.roll(a, -1, axis=0)
            ab = b - a
            t = np.clip(((pts[:, None, :] - a) * ab).sum(-1) / (ab * ab).sum(-1), 0, 1)
            dist = np.hypot(*(pts[:, None, :] - (a + t[..., None] * ab)).transpose(2, 0, 1)).min(axis=1)
            ins |= dist <= pad_deg * 3600
        return ins

    def outer_radius_deg(self):
        return float(_sep(self.vertices[:, 0], self.vertices[:, 1], self.ra0, self.dec0).max())

    def area_deg2(self):
        x, y = self.vx / 3600, self.vy / 3600
        return float(0.5 * abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1))))


class DiskRegion(Region):
    kind = "disk"

    def contains(self, ra, dec, pad_deg=0.0):
        return _sep(ra, dec, self.ra0, self.dec0) <= self.rg["radius_deg"] + pad_deg

    def outer_radius_deg(self):
        return float(self.rg["radius_deg"])

    def area_deg2(self):
        return float(2 * np.pi * (1 - np.cos(np.radians(self.rg["radius_deg"]))) * np.degrees(1) ** 2)


class BoxRegion(Region):
    kind = "box"

    def contains(self, ra, dec, pad_deg=0.0):
        ra = np.asarray(ra, float)
        dra = pad_deg / np.cos(np.radians(self.dec0))
        r0, r1 = self.rg["ra"]
        d0, d1 = self.rg["dec"]
        return ((((ra - r0 + dra) % 360) <= ((r1 - r0) % 360 + 2 * dra)) & (np.asarray(dec) >= d0 - pad_deg)
                & (np.asarray(dec) <= d1 + pad_deg))

    def outer_radius_deg(self):
        r0, r1 = self.rg["ra"]
        d0, d1 = self.rg["dec"]
        return float(_sep(np.r_[r0, r0, r1, r1], np.r_[d0, d1, d0, d1], self.ra0, self.dec0).max())

    def area_deg2(self):
        r0, r1 = self.rg["ra"]
        d0, d1 = np.radians(self.rg["dec"])
        return float(((r1 - r0) % 360) * np.degrees(np.sin(d1) - np.sin(d0)))


KINDS = {"strip": StripRegion, "polygon": PolygonRegion, "disk": DiskRegion, "box": BoxRegion}


def make_region(cfg_or_rg, ra0=None, dec0=None) -> Region:
    """Region object from a Config (uses ``cfg.region`` and the config centre) or from a region dict + centre."""
    if hasattr(cfg_or_rg, "region"):
        rg, ra0, dec0 = cfg_or_rg.region, cfg_or_rg.ra0, cfg_or_rg.dec0
    else:
        rg = cfg_or_rg
    k = rg.get("kind")
    if k not in KINDS:
        raise ValueError(f"unknown region kind {k!r}; choose from {sorted(KINDS)}")
    return KINDS[k](rg, ra0, dec0)


def _sep(ra, dec, ra0, dec0):
    v = _unit(np.asarray(ra, float), np.asarray(dec, float))
    return np.degrees(np.arccos(np.clip(v @ _unit(ra0, dec0), -1, 1)))


def _untangent(x_arcsec, y_arcsec, ra0, dec0):
    """Inverse gnomonic projection (frames.tangent)."""
    x, y = np.radians(np.asarray(x_arcsec) / 3600), np.radians(np.asarray(y_arcsec) / 3600)
    d0, r0 = np.radians(dec0), np.radians(ra0)
    rho = np.hypot(x, y)
    c = np.arctan(rho)
    with np.errstate(invalid="ignore", divide="ignore"):
        dec = np.arcsin(np.cos(c) * np.sin(d0) + np.where(rho > 0, y * np.sin(c) * np.cos(d0) / rho, 0))
    ra = r0 + np.arctan2(x * np.sin(c), rho * np.cos(d0) * np.cos(c) - y * np.sin(d0) * np.sin(c))
    return np.degrees(ra) % 360, np.degrees(dec)

