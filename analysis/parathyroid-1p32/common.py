"""Shared definitions for the parathyroid-1p32 analysis."""
import math

from scipy.stats import norm

# Looked-up variants: GRCh38 and GRCh37 positions, reference/alternative alleles (GRCh38 forward strand) and the allele
# to which every effect is oriented (the 1p32 risk allele, or the PTH-raising allele for the control loci).
TARGETS = {
    "rs112174050": {"chr": "1", "pos38": 51115799, "pos37": 51581471, "ref": "C", "alt": "T", "risk": "T"},
    "rs41287288": {"chr": "1", "pos38": 51294475, "pos37": 51760147, "ref": "T", "alt": "C", "risk": "C"},
    "rs113487566": {"chr": "1", "pos38": 51133366, "pos37": 51599038, "ref": "C", "alt": "T", "risk": "T"},
    "rs78132596": {"chr": "1", "pos38": 51115895, "pos37": 51581567, "ref": "A", "alt": "T", "risk": "T"},
    "rs80219979": {"chr": "1", "pos38": 51074138, "pos37": 51539810, "ref": "A", "alt": "G", "risk": "G"},
    "rs184105748": {"chr": "1", "pos38": 51118793, "pos37": 51584465, "ref": "C", "alt": None, "risk": None},
    "rs6127099": {"chr": "20", "pos38": 54114863, "pos37": 52731402, "ref": "A", "alt": "T", "risk": "T"},
    "rs73186030": {"chr": "3", "pos38": 122294618, "pos37": 122013465, "ref": "C", "alt": "T", "risk": "T"},
    "rs4074995": {"chr": "5", "pos38": 177370342, "pos37": 176797343, "ref": "A", "alt": "G", "risk": "G"},
}
CONTROLS = {"rs6127099": "CYP24A1", "rs73186030": "CASR", "rs4074995": "RGS14"}


def se_from_p(beta, p):
    """Standard error implied by an estimate and its two-sided p (for files that report OR and p only)."""
    return abs(beta) / norm.isf(p / 2)


def p_from_z(z):
    return 2 * norm.sf(abs(z))


def ivw(betas, ses):
    w = [1 / s ** 2 for s in ses]
    b = sum(wi * bi for wi, bi in zip(w, betas)) / sum(w)
    s = 1 / math.sqrt(sum(w))
    q = sum(wi * (bi - b) ** 2 for wi, bi in zip(w, betas))
    return b, s, p_from_z(b / s), q
