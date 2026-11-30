"""
Pure-stdlib structural variant and genotype enums and size-binning helpers.

Separated from vcf2df so core bench and collapse workflows do not import pandas or joblib.
"""
import sys
from enum import Enum


class GT(Enum):
    """Genotypes."""

    REF = 0
    HET = 1
    HOM = 2
    NON = 3
    UNK = 4


class SV(Enum):
    """SV types."""

    SNP = 0
    DEL = 1
    INS = 2
    DUP = 3
    INV = 4
    NON = 5
    BND = 6
    UNK = 7


SZBINS = [
    "SNP", "[1,5)", "[5,10)", "[10,15)", "[15,20)", "[20,30)", "[30,40)",
    "[40,50)", "[50,100)", "[100,200)", "[200,300)", "[300,400)",
    "[400,600)", "[600,800)", "[800,1k)", "[1k,2.5k)", "[2.5k,5k)", ">=5k",
]
SZBINMAX = [
    1, 5, 10, 15, 20, 30, 40, 50, 100, 200,
    300, 400, 600, 800, 1000, 2500, 5000, sys.maxsize,
]
QUALBINS = [f"[{x},{x + 10})" for x in range(0, 100, 10)] + [">=100"]


def get_svtype(svtype):
    """Turn an SVTYPE string into a kd_truvari.SV enum value."""
    try:
        return SV.__members__[svtype]
    except KeyError:
        return SV.UNK


def get_sizebin(sz):
    """Bin a given size into SZBINS."""
    sz = abs(sz)
    for key, maxval in zip(SZBINS, SZBINMAX):
        if sz < maxval:
            return key
    return None


def get_gt(gt):
    """Turn a genotype tuple into a kd_truvari.GT enum value."""
    if None in gt:
        return GT.NON
    if len(gt) != 2:
        return GT.UNK
    if gt == (0, 0):
        return GT.REF
    if gt[0] != gt[1]:
        return GT.HET
    return GT.HOM


def get_scalebin(x, rmin=0, rmax=100, tmin=0, tmax=100, step=10):
    """Scale variable x from rdomain to tdomain with step sizes."""
    newx = (x - rmin) / (rmax - rmin) * (tmax - tmin) + tmin
    pos = 0
    for pos, i in enumerate(range(tmin, tmax, step)):
        if newx < i + step:
            return f"[{i},{i + step})", pos
    return f">={tmax}", pos + 1
