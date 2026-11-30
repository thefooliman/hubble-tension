import matplotlib.pyplot as plt
import numpy as np

# (H0, sigma)
planck=(67.40,0.50)
shoes=(73.04,1.04)
cchp=(69.80,1.70)


def gauss(x,mu,s):
    return np.exp(-0.5*((x-mu)/s)**2)/(s*np.sqrt(2*np.pi))


def sigdiff(a,b):
    # unabhängig
    dx=a[0]-b[0]
    var=a[1]**2+b[1]**2
    return abs(dx)/np.sqrt(var)


def main():
    rows=[
        ("Planck 2018 (CMB)",planck,"royalblue"),
        ("SH0ES 2022 (lokal)",shoes,"darkorange"),
        ("CCHP 2021 (TRGB)",cchp,"seagreen")
    ]

    fig,ax=plt.subplots(figsize=(7,4.5))
    x=np.linspace(60,80,800)
    for tag,(mu,s),col in rows:
        y=gauss(x,mu,s)
        ax.fill_between(x,y,color=col,alpha=0.15)
        ax.plot(x,y,color=col,lw=2.5,label=f"{tag}: {mu:g} ± {s:g}")
        ax.plot(mu,gauss(mu,mu,s),"o",color=col,ms=5)

    t1=sigdiff(planck,shoes)
    t2=sigdiff(planck,cchp)
    t3=sigdiff(shoes,cchp)
    assert t1>4, f"tension={t1}"

    ax.annotate("",xy=(shoes[0],0.84),xytext=(planck[0],0.84),
                arrowprops={"arrowstyle":"<->","color":"0.4"})
    ax.text((planck[0]+shoes[0])/2,0.85,f"{t1:.1f}σ",ha="center",va="bottom")

    ax.set_xlabel("H0 [km/s/Mpc]")
    ax.set_ylabel("Dichte")
    ax.set_xlim(60,80)
    ax.set_ylim(0,0.92)
    ax.grid(True,axis="y",linestyle=":",alpha=0.5)
    ax.legend(loc="upper center",bbox_to_anchor=(0.5,-0.15),ncol=3,fontsize=8,frameon=False)
    ax.set_title("Hubble-Spannung",fontsize=14)

    fig.savefig("plots/hubble_tension_gaussian.png",dpi=150,bbox_inches="tight")

    dmu=5*np.log10(shoes[0]/planck[0])
    assert 0.1<dmu<0.3, f"dmu={dmu}"

    print(f"Planck-SH0ES: {t1:.1f} sigma")
    print(f"Planck-CCHP:  {t2:.1f} sigma")
    print(f"SH0ES-CCHP:   {t3:.1f} sigma")
    print(f"required shift: {dmu:.2f} mag")


if __name__=="__main__":
    main()
