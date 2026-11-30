import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde

H0_0=73.0
a0=-5.0
b0=-3.0
g0=-0.2

dfeh=0.3
ebv0=0.2
logp0=1.35

nstar=100
nloop=10000
scatter=0.10
phot=0.05

err_a=0.02
err_b=0.01
err_g=0.10
err_rv=0.10
err_z=0.10


def run_mc(seed=0):
    rng=np.random.default_rng(seed)

    logp=rng.uniform(0.7,2.0,nstar)
    feh=rng.normal(0,0.2,nstar)
    ebv=np.clip(rng.normal(ebv0,0.1,nstar),0,None)

    X=np.ones((nstar,3))
    X[:,1]=logp-1
    X[:,2]=feh
    XtXi=np.linalg.inv(X.T@X)

    h0s=np.empty(nloop)
    for i in range(nloop):
        m=a0+b0*(logp-1)+g0*feh
        m+=rng.normal(0,scatter,nstar)
        m+=rng.normal(0,phot,nstar)

        # Fit-Bias
        dm1=(XtXi@(X.T@m))[0]-a0

        da=rng.normal(0,err_a)
        db=rng.normal(0,err_b)
        dg=rng.normal(0,err_g)
        drv=rng.normal(0,err_rv)
        dz=rng.normal(0,err_z)

        # Systematik (mag)
        dm_sys=da+db*(logp0-1)+dg*dfeh+g0*dz-drv*ebv0
        h0s[i]=H0_0*10**(-(dm1+dm_sys)/5)

    return h0s,ebv


h0s,ebv=run_mc()
mean=h0s.mean()
sd=h0s.std()

assert np.isfinite(h0s).all()
assert 0.01<sd/H0_0<0.1, f"spread={sd/H0_0}"

print(f"{nloop} draws, {nstar} Cepheids")
print(f"sample mean E(B-V) = {ebv.mean():.2f}")
print(f"H0 = {mean:.2f} +/- {sd:.2f} km/s/Mpc")
print(f"relative spread = {100*sd/H0_0:.1f} %")

fig,(ax1,ax2)=plt.subplots(1,2,figsize=(10,4))

ax1.hist(h0s,bins=45,density=True,color="skyblue",alpha=0.6)
xs=np.linspace(h0s.min(),h0s.max(),300)
ax1.plot(xs,gaussian_kde(h0s)(xs),color="navy",lw=2)
ax1.axvline(H0_0,color="k",lw=1)
ax1.text(H0_0+0.2,0.97,"Referenz 73.0",transform=ax1.get_xaxis_transform(),fontsize=8,va="top")
ax1.text(0.03,0.97,f"H0 = {mean:.1f} ± {sd:.1f}",transform=ax1.transAxes,fontsize=9,va="top")
ax1.set_title("H0-Verteilung",fontsize=11)
ax1.set_xlabel("H0 [km/s/Mpc]")
ax1.set_ylabel("Dichte")
ax1.set_xlim(67.5,78.5)

terms=[
    ("Metallizität γ",err_g*dfeh),
    ("[Fe/H]-Versatz",abs(g0)*err_z),
    ("Rötung RV",err_rv*ebv0),
    ("Nullpunkt α",err_a),
    ("Steigung β",err_b*(logp0-1))
]
mag2H0=np.log(10)/5*H0_0
names=[k for k,_ in terms]
vals=np.array([v for _,v in terms])*mag2H0
y=np.arange(len(terms))

ax2.barh(y,2*vals,left=H0_0-vals,height=0.55,color="steelblue")
ax2.axvline(H0_0,color="k",lw=1)
ax2.set_yticks(y)
ax2.set_yticklabels(names)
ax2.invert_yaxis()
ax2.set_xlabel("H0 [km/s/Mpc]")
ax2.set_title("Systematik (±1σ)",fontsize=11)

fig.suptitle("Monte Carlo: Cepheiden",fontsize=13)
fig.tight_layout()
fig.savefig("plots/monte_carlo_h0.png",dpi=200,bbox_inches="tight")
