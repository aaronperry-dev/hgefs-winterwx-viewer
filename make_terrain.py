"""One-time helper: writes terrain_0p25.bin (model terrain, m) from GFS 0.25-degree HGT:surface for the domain in
hgefs_source.py. Rerun only if the domain changes:  python make_terrain.py YYYYMMDD"""
import sys
import numpy as np
import hgefs_source as H

url = f"https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{sys.argv[1]}/00/atmos/gfs.t00z.pgrb2.0p25.f000"
z = H.fetch_fields(H.Client(), url, {("HGT", "surface", None): "z"})["z"]
z.astype("<f4").tofile(H.TERRAIN)
print(z.shape, z.min(), z.max())
