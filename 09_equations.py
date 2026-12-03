# 09_equations.py
# renders the poster equations as png (matplotlib mathtext)
# Claude generated this, I did not write this myself.
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
matplotlib.rcParams['mathtext.fontset']='cm'
eqs={
'fba':r'$\max_{v}\ c^{\top}v\quad \mathrm{subject\ to}\quad S\,v=0,\quad lb\leq v\leq ub$',
'ode':r'$\dfrac{dC}{dt}=k_La\,(C^{*}-C)\;-\;q_{O_2}(C)\,X\;-\;r_{\mathrm{root}}(C)$',
'mm':r'$q_{O_2}\leq\dfrac{q_{\max}\,C}{K_s+C}\qquad r_{\mathrm{root}}=\dfrac{r_{\max}\,C}{K_{\mathrm{root}}+C}$',
'rac':r'$\mathrm{C_6H_{12}O_6}+\mathrm{O_2}\rightarrow\mathrm{C_4H_8O_2}+2\,\mathrm{CO_2}+2\,\mathrm{H_2O}$',
'rbd':r'$\mathrm{C_6H_{12}O_6}+\frac{1}{2}\,\mathrm{O_2}\rightarrow\mathrm{C_4H_{10}O_2}+2\,\mathrm{CO_2}+\mathrm{H_2O}$',
'logit':r'$f_{\mathrm{AC}}=\dfrac{\mathrm{AC}}{\mathrm{AC}+\mathrm{BD}}=\dfrac{1}{1+e^{-k\,(q_{O_2}-x_0)}}$',
'pred':r'$\dfrac{C\!:\!O^{*}_{\mathrm{BD}}}{C\!:\!O^{*}_{\mathrm{AC}}}=\dfrac{1.0\ \mathrm{O_2/glucose}}{0.5\ \mathrm{O_2/glucose}}=2.0$',
}
for k,s in eqs.items():
    fig=plt.figure(figsize=(0.01,0.01))
    fig.text(0,0,s,fontsize=40,color='#13294B')
    fig.savefig(k+'.png',dpi=200,transparent=True,bbox_inches='tight',pad_inches=0.04)
    plt.close(fig)
