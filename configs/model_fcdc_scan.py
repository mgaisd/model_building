import copy
from magiconfig import MagiConfig
from model_fcdc_base import config as base
from svjHelper import masses_snowmass, fcdc_config, fcdc_config_simp, fcdc_rinv

mpi = 6
ratios = [0.3, 0.6, 1.0, 1.4, 1.6, 1.7, 2.0, 2.5]
# probVector scan at one mpi/Lambda per regime (2-body, 3-body); the Lambda scan uses the base probVector
pvectors = [0.1, 0.2, 0.5, 0.75]
pvector_ratios = [0.6, 1.7]
Nc, Nf, Ns = 3, 3, 1

def tag(value):
    return '{:g}'.format(value).replace('.', 'p')

def add_models(config, ratio, pvector=None):
    # complete and simplified model at one point, as <name>_full and <name>_simp
    name = f'r{tag(ratio)}' + (f'_pv{tag(pvector)}' if pvector is not None else '')
    common = masses_snowmass(config=copy.deepcopy(base), scale=mpi/ratio, mpi_over_scale=ratio)
    if pvector is not None:
        common.pvector = pvector
    _, full = fcdc_config(common=common, Nc=Nc, Nf=Nf, Ns=Ns)
    setattr(config, f'{name}_full', full)
    simp_common = copy.deepcopy(common)
    simp_common.spectrum = 'fcdcSimp'
    simp_common.Nc, simp_common.Nf = Nc, Nf
    _, simp = fcdc_config_simp(common=simp_common, rinv=fcdc_rinv(Nf=Nf, Ns=Ns))
    setattr(config, f'{name}_simp', simp)

config = MagiConfig()
for ratio in ratios:
    add_models(config, ratio)
for ratio in pvector_ratios:
    for pvector in pvectors:
        add_models(config, ratio, pvector)
