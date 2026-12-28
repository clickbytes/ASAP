"""The 58 pre-listed gate variants and the diagnostics of prelisted-variants.md."""
import numpy as np

# (name, family, row filter, keyword arguments)
GATE = []


def _add(name, family, query=None, **kw):
    GATE.append((name, family, query, kw))


_add("B00", "baseline")
for n, v in (("M010", .10), ("M015", .15), ("M050", .50)):
    _add(n, "mass bins", mw=v)
for n, v in (("Mo25", .25), ("Mo50", .5), ("Mo75", .75)):
    _add(n, "mass bins", mo=v)
for n, v in (("D025", .025), ("D050", .05), ("D200", .20)):
    _add(n, "D4000 bins", dw=v)
for n, v in (("Do25", .25), ("Do50", .5), ("Do75", .75)):
    _add(n, "D4000 bins", do=v)
_add("J_fine", "joint bins", mw=.10, dw=.05)
_add("J_coarse", "joint bins", mw=.5, dw=.2)
_add("N10", "minimum count", N=10)
_add("N100", "minimum count", N=100)
_add("S_nf", "support and weights", support="nf")
_add("S_nf10", "support and weights", support="nf", N=10)
for w in ("near", "far", "equal"):
    _add("W_" + w, "support and weights", weights=w)
_add("Z03", "near lower redshift", edges=(.03, .06, .10, .14, .22))
_add("Z04", "near lower redshift", edges=(.04, .06, .10, .14, .22))
for n, e in (("E_near05", (.02, .05, .10, .14, .22)), ("E_near07", (.02, .07, .10, .14, .22)),
             ("E_far12", (.02, .06, .10, .12, .22)), ("E_far16", (.02, .06, .10, .16, .22)),
             ("E_far18", (.02, .06, .10, .14, .18)), ("E_far20", (.02, .06, .10, .14, .20)),
             ("E_shift_m", (.02, .05, .09, .13, .21)), ("E_shift_p", (.03, .07, .11, .15, .23))):
    _add(n, "shell edges", edges=e)
_add("SN5", "line S/N", "sn_oiii_5007>=5")
_add("SN10", "line S/N", "sn_oiii_5007>=10")
_add("ALL5", "line S/N", "sn_min>=5")
_add("ALL10", "line S/N", "sn_min>=10")
_add("R_ang", "size and aperture", extra=[("petror50_r", [1.5, 2, 2.5, 3, 4, 6])])
_add("R_ang2", "size and aperture", extra=[("petror50_r", [2, 3])])
_add("R_kpc", "size and aperture", extra=[("Rkpc", [2, 3, 4, 6, 9])])
for n, col, width in (("H_raw", "lha_raw", .25), ("H_dust", "lha", .25), ("H_dust50", "lha", .5),
                      ("H_sd", "lha_sd", .25), ("H_ssfr", "lha_s", .25)):
    _add(n, "star formation", extra=[(col, width)])
_add("SFR_cat", "star formation", "sfr_tot_p50>-99", extra=[("sfr_tot_p50", .25)])
_add("Mr210", "completeness", "Mr<-21.0")
_add("Mr215", "completeness", "Mr<-21.5")
_add("Mr220", "completeness", "Mr<-22.0")
_add("Mr_class", "completeness", extra=[("Mr", .5)])
_add("r176", "completeness", "modelmag_r-extinction_r<17.6")
_add("Mass105", "completeness", "lgm_tot_p50>=10.5")
_add("AGN_K", "AGN cut", "n2<0.05 and kauf<0")
_add("AGN_K01", "AGN cut", "n2<-0.05 and o3<0.61/(n2+0.1-0.05)+1.3-0.1")
_add("Q_flux", "data quality", "h_alpha_flux<1e7 and h_beta_flux<1e7 and oiii_5007_flux<1e7 and nii_6584_flux<1e7")
_add("Q_d4000", "data quality", "d4000_err<=0.03")
_add("C_sfr_ap", "combined", extra=[("lha", .5), ("petror50_r", [2, 3])])
_add("C_complete", "combined", "Mr<-21.5", extra=[("lha", .5)])
_add("C_z04_ap", "combined", edges=(.04, .06, .10, .14, .22), extra=[("petror50_r", [2, 3])])
assert len(GATE) == 58

DIAGNOSTIC = [
    ("O_mass", dict(dims=("mass",))), ("O_d4000", dict(dims=("d4",))),
    ("O_mass_sfr", dict(dims=("mass",), extra=[("lha", .25)])),
    ("O_mass_r", dict(dims=("mass",), extra=[("petror50_r", [1.5, 2, 2.5, 3, 4, 6])])),
    ("I_N2", dict(yc="y_n2")),
]
