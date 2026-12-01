"""Are the porosity fields of 742-841 the same pattern? Pairwise correlation of the active-cell porosity (GSG) between
realizations, per-layer correlation, and the same for two realizations of the previous batch (642-741) for reference."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'Z:/jding/GitHub_Oak/CMG_simulation_processing/02_code/src')
from pre_extract_properties_from_gsg import read_gsg
RAW = 'Z:/jding/GitHub_Oak/CMG_simulation_processing/01_data/geothermal_Vienna/raw/pre_Petrel_realizations/'
def g(r, p='POROSITY'):
    return read_gsg(f'{RAW}JD_GEOTHERMAL_{r}/JD_GEOTHERMAL_{r}_{p}.GSG')
new = [742, 743, 772, 800, 841]
old = [642, 643, 700]
X = {r: g(r) for r in new + old}
C = pd.DataFrame(np.corrcoef([X[r] for r in new + old]), index=new + old, columns=new + old)
print('Pearson correlation of active-cell porosity between realizations:'); print(C.round(4).to_string())
# is one an affine map of another?
for a, b in [(742, 743), (742, 841), (642, 643)]:
    A, B = X[a], X[b]
    k, c = np.polyfit(A, B, 1); res = B - (k * A + c)
    print(f'{b} = {k:.4f} * {a} + {c:.5f}; residual std {res.std():.2e} (std of {b} {B.std():.4f}); identical values {np.mean(A == B):.3f}')
# rank correlation (monotone transform?)
from scipy.stats import spearmanr
print('Spearman 742-743', spearmanr(X[742], X[743])[0], ' 642-643', spearmanr(X[642], X[643])[0])
K = {r: g(r, 'PERM_I') for r in (742, 743)}
print('PERMX corr log10 742-743', np.corrcoef(np.log10(K[742]), np.log10(K[743]))[0, 1])
