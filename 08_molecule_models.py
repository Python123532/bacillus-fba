# 08_molecule_models.py
# ball-and-stick pictures of acetoin and 2,3-butanediol for the poster
# Claude generated this, I did not write this myself.
# needs: pip install rdkit
# writes acetoin.png and butanediol.png
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from rdkit import Chem
from rdkit.Chem import AllChem
COL={'C':(0.30,0.32,0.36),'O':(0.86,0.16,0.14),'H':(0.93,0.93,0.95)}
RAD={'C':0.36,'O':0.34,'H':0.22}
def render(smi,name,rot):
    m=Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m,randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    X=m.GetConformer().GetPositions(); X-=X.mean(0)
    # principal axes so the long axis is horizontal
    u,s,vt=np.linalg.svd(X); X=X@vt.T
    a,b=np.radians(rot)
    Rx=np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]]); Ry=np.array([[np.cos(b),0,np.sin(b)],[0,1,0],[-np.sin(b),0,np.cos(b)]])
    X=X@Rx.T@Ry.T
    el=[at.GetSymbol() for at in m.GetAtoms()]
    fig,ax=plt.subplots(figsize=(8,6),dpi=200); ax.set_aspect('equal'); ax.axis('off')
    items=[]
    for bd in m.GetBonds():
        i,j=bd.GetBeginAtomIdx(),bd.GetEndAtomIdx(); items.append(((X[i,2]+X[j,2])/2-0.01,'b',i,j,bd.GetBondTypeAsDouble()))
    for i in range(len(el)): items.append((X[i,2],'a',i))
    for it in sorted(items,key=lambda t:t[0]):
        if it[1]=='b':
            _,_,i,j,o=it; p,q=X[i,:2],X[j,:2]; mid=(p+q)/2
            d=q-p; n=np.array([-d[1],d[0]]); n/=np.linalg.norm(n)
            offs=[0] if o==1 else [-0.07,0.07]
            for off in offs:
                for (s0,s1,c) in [(p,mid,COL[el[i]]),(mid,q,COL[el[j]])]:
                    ax.plot([s0[0]+n[0]*off,s1[0]+n[0]*off],[s0[1]+n[1]*off,s1[1]+n[1]*off],color='black',lw=11 if o==1 else 7,solid_capstyle='round',zorder=1)
                    ax.plot([s0[0]+n[0]*off,s1[0]+n[0]*off],[s0[1]+n[1]*off,s1[1]+n[1]*off],color=c,lw=8 if o==1 else 4.5,solid_capstyle='round',zorder=1)
        else:
            i=it[2]; c=np.array(COL[el[i]]); r=RAD[el[i]]; x,y=X[i,:2]
            ax.add_patch(Circle((x,y),r,color='black',zorder=2))
            for k in range(30):
                t=k/29; rr=r*(0.97-0.75*t); sh=np.clip(c*(0.55+0.45*t)+0.55*t**3,0,1)
                ax.add_patch(Circle((x-0.28*r*t,y+0.28*r*t),rr,color=sh,zorder=2,lw=0))
    lo=X[:,:2].min(0)-0.6; hi=X[:,:2].max(0)+0.6
    ax.set_xlim(lo[0],hi[0]); ax.set_ylim(lo[1],hi[1])
    fig.savefig(name,transparent=True,bbox_inches='tight',pad_inches=0.05)
render('C[C@@H](O)C(C)=O','acetoin.png',(20,15))  # (R)-acetoin
render('C[C@@H](O)[C@@H](C)O','butanediol.png',(20,15))  # (2R,3R), the isomer iYO844 makes
