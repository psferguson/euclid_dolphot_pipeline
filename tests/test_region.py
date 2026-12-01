"""region.py: great-circle frame, strip / polygon / disk / box regions."""
import numpy as np
import pytest
from astropy.coordinates import SkyCoord

from euclid_dolphot.region import GreatCircleFrame, make_region

C = (66.185608, -21.186781)


def test_frame_roundtrip_and_orientation():
    f = GreatCircleFrame(*C, 65)
    p1, p2 = np.array([-2.0, 0.3, 1.5, 0.0]), np.array([0.0, -0.4, 0.5, 0.2])
    ra, dec = f.to_radec(p1, p2)
    q1, q2 = f.to_phi(ra, dec)
    assert np.allclose(q1, p1, atol=1e-9) and np.allclose(q2, p2, atol=1e-9)
    c = SkyCoord(*C, unit="deg")
    a = SkyCoord(*f.to_radec(1.0, 0.0), unit="deg")
    assert abs(c.position_angle(a).deg - 65) < 1e-6 and abs(c.separation(a).deg - 1.0) < 1e-9
    b = SkyCoord(*f.to_radec(0.0, 0.5), unit="deg")      # +phi2 is to the left of +phi1 (PA 65 - 90)
    assert abs(c.position_angle(b).deg - 335) < 1e-6


def test_from_endpoints():
    f = GreatCircleFrame(*C, 65)
    e1, e2 = f.to_radec(-2.0, 0.0), f.to_radec(1.5, 0.0)
    g, half = GreatCircleFrame.from_endpoints(*e1, *e2)
    assert abs(half - 1.75) < 1e-9
    r = make_region({"kind": "strip", "endpoints": [list(e1), list(e2)], "half_width_deg": 0.5}, *C)
    assert np.allclose(r.phi1, (-1.75, 1.75)) and r.phi2 == (-0.5, 0.5)
    assert np.allclose(g.to_phi(*e2), (1.75, 0), atol=1e-9)


def test_strip_contains_area_radius():
    r = make_region({"kind": "strip", "pa_deg": 65, "phi1": [-2.0, 1.5], "phi2": [-0.5, 0.5]}, *C)
    ra, dec = r.frame.to_radec(np.array([0, 1.4, 1.6, 0, -2.05]), np.array([0, 0.45, 0, 0.6, 0]))
    assert list(r.contains(ra, dec)) == [True, True, False, False, False]
    assert list(r.contains(ra, dec, pad_deg=0.15)) == [True, True, True, True, True]
    assert abs(r.area_deg2() - 3.5) < 0.01 and abs(r.outer_radius_deg() - np.hypot(2.0, 0.5)) < 0.01
    ra, dec, cov = r.sample()
    assert cov.all() and len(ra) == 421 * 121 and r.contains(ra, dec, pad_deg=1e-9).all()   # grid includes the edges
    with pytest.raises(ValueError):
        make_region({"kind": "strip", "pa_deg": 0, "phi1": [1, -1], "phi2": [-1, 1]}, *C)


def test_polygon():
    r = make_region({"kind": "polygon", "vertices": [[65, -22], [67, -22], [67, -20], [65, -20]], "step_arcmin": 3}, 66, -21)
    assert list(r.contains([66, 64.9, 68], [-21, -21, -21])) == [True, False, False]
    assert list(r.contains([66, 64.9, 68], [-21, -21, -21], pad_deg=0.1)) == [True, True, False]
    assert abs(r.area_deg2() - 2 * 2 * np.cos(np.radians(21))) < 0.05
    ra, dec, cov = r.sample()
    assert len(ra) > 100 and r.contains(ra, dec, pad_deg=1e-6).all()


def test_disk_box_and_unknown():
    d = make_region({"kind": "disk", "radius_deg": 1.0}, 10, 0)
    assert list(d.contains([10.5, 11.2], [0, 0])) == [True, False] and d.outer_radius_deg() == 1.0
    assert abs(d.area_deg2() - np.pi) < 0.01
    b = make_region({"kind": "box", "ra": [359.5, 0.5], "dec": [-1, 1]}, 0, 0)     # wraps RA = 0
    assert list(b.contains([359.8, 0.2, 1.0], [0, 0, 0])) == [True, True, False]
    with pytest.raises(ValueError):
        make_region({"kind": "hexagon"}, 0, 0)
