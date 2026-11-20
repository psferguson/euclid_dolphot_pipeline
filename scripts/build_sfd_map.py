"""Build the SFD98 E(B-V) map used by the merge: full-sky HEALPix, EQUATORIAL (ICRS), NEST, nside 2048 (1.7'), raw SFD98
scale (no 0.86 rescale), sampled from the dustmaps SFD files (4096^2 ZEA, 2.37' pixels) at each pixel centre.
Needs healpy and dustmaps (`pip install dustmaps`, then `python -c "import dustmaps.sfd; dustmaps.sfd.fetch()"`).
usage: python build_sfd_map.py [out.fits]
"""
import sys
import numpy as np
import healpy as hp
from astropy.coordinates import SkyCoord
import astropy.units as u
from dustmaps.sfd import SFDQuery

NSIDE = 2048
OUT = sys.argv[1] if len(sys.argv) > 1 else "sfd98_ebv_equ_nest_n2048.fits"
q = SFDQuery()
npix = hp.nside2npix(NSIDE)
m = np.empty(npix, np.float32)
step = 4 * 1024 ** 2
for i0 in range(0, npix, step):
    ra, dec = hp.pix2ang(NSIDE, np.arange(i0, min(i0 + step, npix)), nest=True, lonlat=True)
    m[i0:i0 + len(ra)] = q(SkyCoord(ra * u.deg, dec * u.deg, frame="icrs"))
hp.write_map(OUT, m, nest=True, coord="C", dtype=np.float32, overwrite=True, column_names=["EBV_SFD98"])
print("wrote", OUT, "median %.4f, max %.2f" % (np.median(m), m.max()))
