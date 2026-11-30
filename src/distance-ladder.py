import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

# schematisch; 2/5/7%
dt=[1e-3,1e1,1e2]
err=[1e-3*0.02,1e1*0.05,1e2*0.07]

fig,ax=plt.subplots(figsize=(7,4.4))

ax.hlines([0,1,2],[1e-4,1e-2,3e1],[1e-2,4e1,1e4],colors=["tab:blue","tab:orange","tab:green"],lw=5)
ax.plot(dt,[0,1,2],"o",color="k",ms=6)
ax.errorbar(dt,[0,1,2],xerr=err,fmt="none",ecolor="k",capsize=4)

for y,lab in enumerate(["1 kpc · ±2 %","10 Mpc · ±5 %","100 Mpc · ±7 %"]):
    ax.text(dt[y],y+0.26,lab,ha="center",va="bottom")
for y,meth in enumerate(["trigonometrisch","Leavitt-Gesetz","Standardkerze"]):
    ax.text([1e-2,4e1,1e4][y],y-0.26,meth,ha="right",va="top",color="0.5")

ax.set_xscale("log")
ax.set_xlim(5e-5,2e4)
ax.set_ylim(-0.55,2.55)
ax.set_yticks([0,1,2])
ax.set_yticklabels(["Sprosse 1: Geometrische Parallaxen (Gaia)",
                    "Sprosse 2: Cepheiden (HST / JWST)",
                    "Sprosse 3: Typ-Ia-Supernovae (SNe Ia)"])
ax.tick_params(axis="y",length=0)
ax.xaxis.set_major_locator(mticker.LogLocator(base=10))
ax.xaxis.set_major_formatter(mticker.LogFormatterMathtext())
ax.set_xlabel("Entfernung [Mpc]")
ax.grid(True,axis="x",linestyle="--",alpha=0.4)
ax.set_title("Distanzleiter",fontsize=12)

fig.tight_layout()
fig.savefig("plots/distance_ladder.pdf")
