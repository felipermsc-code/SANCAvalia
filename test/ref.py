"""Gera valores de referência com scipy/statsmodels: python3 test/ref.py > ref.json && node test/engine.test.js ref.json"""
import json, numpy as np, scipy.stats as st, statsmodels.api as sm
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.outliers_influence import variance_inflation_factor as vif
D=np.array([[179.38,26620,0,1,0],[245.45,22000,1,1,0],[403.32,6025,1,1,1],[350,3600,0,1,0],[135,6000,0,0,0],[176.86,27000,0,1,0],[230,2000,0,0,0],[331.25,10000,0,1,1],[200,3000,0,0,0],[360,5000,1,1,0],[207,5000,1,0,0],[341.46,5535,1,1,0]])
X=D[:,1:].copy();X[:,0]=np.log(X[:,0]);X=sm.add_constant(X);m=sm.OLS(D[:,0],X).fit();e=m.resid
rng=np.random.default_rng(1);n=len(e);M=np.eye(n)-X@np.linalg.inv(X.T@X)@X.T
Z=rng.standard_normal((400000,n))@M;dw=(np.diff(e)**2).sum()/(e**2).sum();d=(np.diff(Z,axis=1)**2).sum(1)/(Z**2).sum(1)
x=rng.gamma(2,1,30);b=het_breuschpagan(e,X);jb=st.jarque_bera(e)
print(json.dumps(dict(W=st.shapiro(e)[0],Wp=st.shapiro(e)[1],bp=b[0],bpp=b[1],hc3=list(m.HC3_se[1:]),vif=[vif(X,i) for i in range(1,5)],dwp=float((d<dw).mean()),x=list(x),xW=st.shapiro(x)[0],xp=st.shapiro(x)[1],jb=jb[0],dffits=m.get_influence().dffits[0][2])))
