from pathlib import Path

import pandas as pd, numpy as np, matplotlib.pyplot as plt, zipfile

from scipy.stats import spearmanr

file="Clinical_data.xlsx"

df=pd.read_excel(file)

outdir=Path("SGCA_Correlation_Final_XY")

outdir.mkdir(exist_ok=True)

plt.rcParams["font.family"]="Helvetica"

combined='Combined SMuRF Score'

gender='Gender'

onset='Onset_age_years'

sevcol=[c for c in df.columns if str(c).startswith('Disease severity(')][0]

strength_col=[c for c in df.columns if 'muscle strength' in str(c).lower()][0]

df["SeverityDuration"]=pd.to_numeric(df['Disease severity_evaluation age'],errors='coerce')-pd.to_numeric(df[onset],errors='coerce')

df["StrengthDuration"]=pd.to_numeric(df['Muscle strength_evaluation age'],errors='coerce')-pd.to_numeric(df[onset],errors='coerce')

df["MRIDuration"]=pd.to_numeric(df['MRI_age'],errors='coerce')-pd.to_numeric(df[onset],errors='coerce')

df["CKDuration"]=pd.to_numeric(df['CK level_evaluation age'],errors='coerce')-pd.to_numeric(df[onset],errors='coerce')

plots=[

("01_Onset.png",onset,"SeverityDuration","Age at onset (years)","Disease duration at severity assessment (years)","UR",False),

("02_Severity.png",sevcol,"SeverityDuration","Disease severity","Disease duration at severity assessment (years)","UR",False),

("03_Strength.png",strength_col,"StrengthDuration","Muscle strength (%)","Disease duration at strength assessment (years)","UL",False),
("04_MRI.png",'MRI_fatty infiltration (%)',"MRIDuration","MRI fatty infiltration (%)","Disease duration at MRI (years)","UR",False),

("05_CK.png",'CK level',"CKDuration","log10(CK level)","Disease duration at CK testing (years)","UR",True),

]

for fname,ycol,durcol,ylabel,cblabel,corner,log in plots:

    d=df[[combined,ycol,durcol,gender]].copy()

    d[ycol]=pd.to_numeric(d[ycol],errors='coerce')

    d=d.dropna()

    y=d[ycol].astype(float)

    if fname=="03_Strength.png" and y.max()<=1.5:

        y=y*100

    if fname=="04_MRI.png" and y.max()<=1:
        y=y*100

    if log:

        y=np.log10(y)

    d["Y"]=y

    d=d.dropna()

    rho,p=spearmanr(d["Y"],d[combined])

    fig,ax=plt.subplots(figsize=(7,6))

    for sx,m in [('M','o'),('F','^')]:

        s=d[d[gender].astype(str).str.upper().str.startswith(sx)]

        sc=ax.scatter(s["Y"],s[combined],c=s[durcol],cmap='viridis',

                      s=90,marker=m,edgecolors='black',linewidths=0.6)

    z=np.polyfit(d["Y"], d[combined], 1)

    xx=np.linspace(d["Y"].min(),d["Y"].max(),100)

    ax.plot(xx,z[0]*xx+z[1],'--',color='black',lw=1.2)

    info=f"○ Male\n△ Female\n\nN = {len(d)}\nρ = {rho:.2f}\nP = {p:.2e}"

    x = 0.03 if corner=="UL" else 0.97
    y = 0.97 if corner in ["UR","UL"] else 0.03
    ha = 'left' if corner=="UL" else 'right'
    va = 'top' if corner in ["UR","UL"] else 'bottom'
    ax.text(

         x,y,

         info,

         transform=ax.transAxes,

         ha=ha,

         va=va,

        multialignment='left',

        fontfamily='DejaVu Sans',

        bbox=dict(facecolor='white',alpha=0.9,edgecolor='gray')

    )

    ax.set_xlabel(ylabel)

    ax.set_ylabel("Combined SMuRF Score")

    if fname=="02_Severity.png":

        ax.set_xlim(0.8,4.2)

        ax.set_xticks([1,2,3,4])

    if fname=="03_Strength.png":

        ax.set_xlim(70,105)

        ticks=[75,80,85,90,95,100]

        ax.set_xticks(ticks)

        ax.set_xticklabels([str(t) for t in ticks])

    if fname=="04_MRI.png":

        ax.set_xlim(-2,102)

        ticks=[0,20,40,60,80,100]

        ax.set_xticks(ticks)

        ax.set_xticklabels([str(t) for t in ticks])

    cb=plt.colorbar(sc,ax=ax)

    cb.set_label(cblabel)

    plt.tight_layout()

    fig.savefig(outdir/fname,dpi=400)

    plt.close(fig)

zip_path="SGCA_Correlation_Final_XY.zip"

with zipfile.ZipFile(zip_path,"w") as z:

    for f in sorted(outdir.iterdir()):

        z.write(f,arcname=f.name)

print(zip_path)
