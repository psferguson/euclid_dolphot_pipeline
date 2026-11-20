"""Standalone SFD98 E(B-V) lookup for environments without the euclid_dolphot package (needs healpy).
usage: python sfd_lookup.py in_radec.npy out_ebv.npy sfd_map.fits
  in : (2, N) float64 array, ra and dec [deg]
  map: full-sky HEALPix, equatorial, NEST, nside 2048 (see build_sfd_map.py)
"""
import sys
import numpy as np
import healpy as hp

rd = np.load(sys.argv[1])
m = hp.read_map(sys.argv[3], nest=True, dtype=np.float32)
np.save(sys.argv[2], m[hp.ang2pix(2048, np.asarray(rd[0], float), np.asarray(rd[1], float), nest=True, lonlat=True)].astype(np.float32))
