import os
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

os.makedirs("plots", exist_ok=True)

# Planck 2018
c=299792.458
H0planck=67.4
hplanck=H0planck/100
omh2=0.1430
obh2=0.02237
orh2=4.18e-5
ogammah2=2.473e-5
thetastar=0.010409

Gyr=977.8
zmax=1e6    # weit über z_*
amin=1e-5   # fehlende Zeit vernachlässigbar


def E(z,Om,OL,Or):
    # flat
    return np.sqrt(Om*(1+z)**3+OL+Or*(1+z)**4)


def zrec(obh2,omh2):
    # Hu & Sugiyama 1996, Gl. (4)
    g1=0.0783*obh2**-0.238/(1+39.5*obh2**0.763)
    g2=0.560/(1+21.1*obh2**1.81)
    return 1048*(1+0.00124*obh2**-0.738)*(1+g1*omh2**g2)


def rsnum(omh2,obh2,orh2,h):
    Om=omh2/h**2; Or=orh2/h**2; OL=1-Om-Or
    zstar=zrec(obh2,omh2)
    def integrand(z):
        R=3*obh2/(4*ogammah2)/(1+z)
        return 1/np.sqrt(3*(1+R))/E(z,Om,OL,Or)
    integral,_=quad(integrand,zstar,zmax,limit=200)
    return c/(100*h)*integral


def Icom(zend,omh2,orh2,h):
    Om=omh2/h**2; Or=orh2/h**2; OL=1-Om-Or
    integral,_=quad(lambda z:1/E(z,Om,OL,Or),0,zend,limit=200)
    return integral


def H0theta(theta,zstar,rs,omh2,orh2):
    def f(h):
        return h-theta*c*Icom(zstar,omh2,orh2,h)/(100*rs)
    assert f(0.5)*f(0.9)<0
    return 100*brentq(f,0.5,0.9)


def main():
    Om=omh2/hplanck**2; Or=orh2/hplanck**2; OL=1-Om-Or

    # ODE-Check
    zz=np.linspace(0,3,200)
    sol=solve_ivp(lambda z,_:3*Om*(1+z)**2+4*Or*(1+z)**3,
                  [0,3],[Om+OL+Or],t_eval=zz,rtol=1e-10,atol=1e-12)
    E_ode=np.sqrt(sol.y[0]); E_ana=E(zz,Om,OL,Or)
    print(f"max |E_ODE - E_analytic| / E_analytic = {np.max(np.abs((E_ode-E_ana)/E_ana)):.2e}")

    zstar=zrec(obh2,omh2)
    # Fit ~4% über Integral
    rs1=44.5*np.log(9.83/omh2)/np.sqrt(1+10*obh2**0.75)
    rs2=rsnum(omh2,obh2,orh2,hplanck)
    DA=c/H0planck*Icom(zstar,omh2,orh2,hplanck)
    H0=H0theta(thetastar,zstar,rs2,omh2,orh2)

    def dtda(a,_):
        return Gyr/(H0planck*a*np.sqrt(Om*a**-3+OL+Or*a**-4))
    t0=solve_ivp(dtda,[amin,1],[0],rtol=1e-10,atol=1e-12).y[0][-1]

    assert abs(H0-67.4)<2, f"H0={H0}"
    assert 13<t0<15, f"t0={t0}"

    print(f"Omega_m = {Om:.4f}, Omega_Lambda = {OL:.4f}")
    print(f"z_* = {zstar:.1f}")
    print(f"r_s = {rs2:.1f} Mpc (fit gives {rs1:.1f})")
    print(f"D_A(z_*) = {DA:.0f} Mpc")
    print(f"H0 from theta_* = {H0:.1f} km/s/Mpc")
    print(f"age = {t0:.2f} Gyr")

    z=np.linspace(0,3,400)
    fig,ax=plt.subplots(figsize=(7,4.4))
    ax.plot(z,E(z,0.315,0.685,0),label=r"Planck-$\Lambda$CDM (0.315, 0.685)")
    ax.plot(z,E(z,1,0,0),label="Materie-dominiert (1, 0)")
    ax.plot(z,E(z,0,1,0),label=r"De-Sitter, nur $\Lambda$ (0, 1)")
    ax.plot(z,E(z,0.5,0.5,0),label="Materiereich (0.5, 0.5)")
    ax.set_xlabel("z")
    ax.set_ylabel(r"$E(z)=H(z)/H_0$")
    ax.set_xlim(0,3)
    ax.set_ylim(0,None)
    ax.legend()
    ax.set_title(r"$H(z)$ für verschiedene Modelle")
    fig.savefig(os.path.join("plots","friedmann_expansion.pdf"))


if __name__=="__main__":
    main()
