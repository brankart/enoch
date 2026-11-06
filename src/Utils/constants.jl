# Physical constants. Every value used in computations must also be a user
# parameter or be written in output metadata, so that results are traceable.

"""
Default Earth radius [m]. This is the value of `ra` in NEMO's `phycst.F90`
(to be checked against the NEMO version that produced the input data).
"""
const DEFAULT_EARTH_RADIUS_M = 6371229.0
