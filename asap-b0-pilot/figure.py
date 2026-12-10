"""Render the two main comparisons with their original metrics."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

ROOT=Path(__file__).parent
def read(name):return json.loads((ROOT/name).read_text(encoding="utf-8"))
def number(x,n):return f"{x:.{n}f}".replace(".",",")

def main():
    met=read("kalibracja.json")["fields"]
    line=read("balmer.json")
    f=read("wyniki.json")["budgets"]["0.25"]["test"]
    c=read("laczenie.json")
    fig,ax=plt.subplots(1,2,figsize=(11.4,4.4),gridspec_kw={"width_ratios":[.98,1.3]})
    fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.75,wspace=.89)
    fig.patch.set_facecolor("#fafaf7")
    for a in ax:
        a.set_facecolor("#fafaf7")
        a.spines[["top","right","left"]].set_visible(False)
        a.tick_params(axis="y",length=0)
        a.grid(axis="x",alpha=.18,zorder=0)
    fig.text(.055,.91,"Co zmienia kalibracja, a co zmienia wybór obserwacji?",fontsize=19,weight="bold",color="#193e42")
    a=ax[0]
    a.set_title("Te same ekspozycje SDSS",loc="left",weight="bold",fontsize=12,pad=14)
    for i,k in enumerate(("G15","G12")):
        row=met[k]
        a.plot([row["corrected_rms"],row["rms"]],[i,i],color="#98aaa7",lw=3)
        a.scatter(row["rms"],i,color="#92622f",s=65,zorder=3,label="Przed korektą" if not i else None)
        a.scatter(row["corrected_rms"],i,color="#086c60",s=65,zorder=3,label="Po korekcie" if not i else None)
    a.set(yticks=[0,1],yticklabels=["G15\nn = 879","G12\nn = 711"],xlim=(0,.037),ylim=(-.65,1.5),xlabel="RMSE między katalogami [dex]")
    a.set_xticks([0,.01,.02,.03]); a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:number(x,2)))
    a.legend(loc="lower center",frameon=False,ncols=2,fontsize=8)
    b=ax[1]
    b.set_title("Wartość decyzji przy ograniczonym budżecie",loc="left",weight="bold",fontsize=12,pad=14)
    rows=[("Filtr względem losowania",f["relative_mse_vs_fixed"]),("Filtr względem prostej reguły",f["relative_mse_vs_simple"]),
          ("Łączenie widm, niższe z",c["low"]["learned_vs_stop"]),("Łączenie widm, wyższe z",c["high"]["learned_vs_stop"])]
    for i,(label,v) in enumerate(rows[::-1]):
        est=100*v["estimate"]; lo,hi=np.array(v["ci95"])*100
        b.errorbar(est,i,xerr=[[est-lo],[hi-est]],fmt="o",capsize=4,lw=2,color="#086c60",zorder=3)
    b.axvline(0,color="#536565",lw=1)
    b.set(yticks=range(4),yticklabels=[r[0] for r in rows[::-1]],ylim=(-.6,3.55),xlim=(-7,12),xlabel="Redukcja MSE [%], przedział 95%")
    fig.text(.055,.035,"Korektę stałą wyznaczono w G09. Łączenie widm porównano z zakończeniem po pierwszym odczycie.",fontsize=9,color="#476066")
    fig.savefig(ROOT/"wynik.png",dpi=180,facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__=="__main__":main()
