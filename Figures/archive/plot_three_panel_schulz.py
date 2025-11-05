import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec
from matplotlib.markers import MarkerStyle
from matplotlib import ticker as mticker
from matplotlib.ticker import LogLocator, MultipleLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import glob
import re

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y


#Importing data
pattern = '../results/schulz_zimm/schulz*/runs_details.dat'
files = glob.glob(pattern)




dws = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]

sorted_data = sorted(zip(dws, files, geos), key=lambda k: k[0], reverse=True)
sorted_dws, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_dws), key=lambda k: k[0], reverse=True)
geos, files,dws  = zip(*sorted_data)



data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]



width = 3.5  

height = width/0.8
fig = plt.figure(constrained_layout=False, dpi=300)
fig.set_size_inches(width, height)


plt.rc('font', family='sans-serif', size=8)
plt.rc('text', usetex=True)
plt.rc('mathtext',fontset='dejavusans')
plt.rc('xtick', labelsize=8)
plt.rc('ytick', labelsize=8)
plt.rc('axes', labelsize=8)
plt.rc('legend', fontsize=7,fancybox=False, framealpha=0.0)
plt.rc('axes', linewidth=0.5)
plt.rc("savefig", dpi=300)
plt.rc("lines", linewidth=1., markersize=3, markeredgewidth=2.5)
mpl.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage{sfmath}'





##### Adding plots
gs1=GridSpec(1,2,wspace = 0.19, hspace=0.0, left=.15, bottom=0.65, right=.97, top=.95)
gs2=GridSpec(1,1, hspace=0.31, left=.15, bottom=0.1, right=.97, top=.56)

ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])
ax21 = plt.subplot(gs2[0,0])





############################
##### Plotting first row ###
############################


axes=[ax11,ax12]

for label in ax11.get_yticklabels():
    label.set_visible(True)
for label in ax12.get_yticklabels():
    label.set_visible(False)



for label in ax11.get_xticklabels():
    label.set_visible(True)
for label in ax12.get_xticklabels():
    label.set_visible(True)



ax11.set_ylabel(r"$h/(a N_{a})$")

ax12.set_xlabel(r"$\sigma w / a$")
ax11.set_xlabel(r"$\sigma w / a$")



for i in range(0,len(axes)):
    axes[i].set_xscale('log')
    axes[i].set_yscale('log')


ref_rrs_convex=np.array([0.1,1,5000]) #0 Is for planar
ref_rrs_concave=np.array([-1.0,-2.0,-5000]) #0 Is for planar

cl=[(0, 0, 1,1),(0.004, 0.522, 0.039,1),(1, 0.659, 0,1)]
pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]
for i in range(0,len(data)):

    if (dws[i]==2.0 or dws[i]==1.2 or dws[i]==1.02 ) and geos[i] == 1:  

        sig=sigs[i]
        thickness_h=thickness[i]
        eez=eezs[i]
        hh=hhs[i]
        kk=kks[i]
        conv=convs[i]
        indices=np.arange(0,len(hh))
 
        indices = indices[ (( (hh>0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) )  ]
        fg=1




        f_hh=hh[indices]
        f_kk=kk[indices]
        f_sig=sig[indices]
        f_thickness=thickness_h[indices]


        for k in range(0,2):
            if k==0:
                ref_rrs=ref_rrs_convex
            elif k==1:
                ref_rrs=ref_rrs_concave
            for j in range(0,len(ref_rrs)):

                aas=np.power(fg*ref_rrs[j]*f_hh,2)
                sig_new=np.power(aas,1.5)*f_sig
                thickness_new=f_thickness*np.power(aas,0.5)
                
    #            print("max A " + str(np.max(aas)) + " min A " + str(np.min(aas)))
                sorted_arrays = sorted(zip(sig_new, thickness_new,f_hh), key=lambda sig_new: sig_new[0])
                x, y, hh_new = zip(*sorted_arrays)

                x=np.array(x)
                y=np.array(y)
                hh_new=np.array(hh_new)

                lab=r"$R / (aN_{a})$ = " +str(ref_rrs[j])
                if j==len(ref_rrs)-1:
                    lab=r"$R / (aN_{a}) = \infty$" 

                temp_x=x

                line='-'
                cl=np.array(cl)
                if k==0:
                    x=x[(hh_new>=0)]
                    y=y[(hh_new>=0)]
                elif k==1:   
                    x=x[(hh_new<=0)]
                    y=y[(hh_new<=0)]
    

#                if  k==0 :
#                    if j==0:
#                        x=x[::12]
#                        y=y[::12]
#                    elif j ==1:
#                        x=x[::4]
#                        y=y[::4] 
           

                if abs(ref_rrs[j])<100 and k==1 and dws[i]!=2.0 :
                    x=x[::4]
                    y=y[::4]

                if dws[i]==1.02:
                    mm='s'
                    line='dotted'
                elif dws[i]==1.2:
                    mm='o'
                    line='dashed'
                elif dws[i]==2.0:
                    mm='^'
                    line='solid'
                if k==0:
#                    if i==0:
#                        ax11.plot(x,y,c=pl_cl[j] ,label=lab)  
#                        ax11.plot(x,y ,ms=3, mew=0.4, marker=mm, markeredgecolor=cl[j],markerfacecolor=(1, 1, 1, 0.1),c=(1,1,1,0))
#                    else:
#                        ax11.plot(x,y ,ms=3, mew=0.4, marker=mm, markeredgecolor=cl[j],markerfacecolor=(1, 1, 1, 0.1),c=pl_cl[j]) 
        
                    ax11.plot(x,y,c=pl_cl[j] ,linestyle=line) 
                elif k==1: 
                    ax12.plot(x,y,c=pl_cl[j] ,linestyle=line) 
#                    if i==0:
#                        ax12.plot(x,y,c=pl_cl[j] ,label=lab)  
#                        ax12.plot(x,y ,ms=3, mew=0.4, marker=mm, markeredgecolor=cl[j],markerfacecolor=(1, 1, 1, 0.1),c=(1,1,1,0))
#                    else:
#                        ax12.plot(x,y ,ms=3, mew=0.4, marker=mm, markeredgecolor=cl[j],markerfacecolor=(1, 1, 1, 0.1),c=pl_cl[j]) 




      


m_cl=(0, 0, 1,1),(0.004, 0.522, 0.039,1),(1, 0.659, 0,1)
legend_elements_ax11 = [Line2D([0], [0], marker='o',color=(1,1,1,1), markerfacecolor=m_cl[0], label=r"$R / (aN_{a})$ = " +str(ref_rrs_convex[0]), markersize=5),
                   Line2D([0], [0], marker='o', color=(1,1,1,0),markerfacecolor=m_cl[1], label=r"$R / (aN_{a})$ = " +str(ref_rrs_convex[1]), markersize=5),
                   Line2D([0], [0], marker='o',color=(1,1,1,0), markerfacecolor=m_cl[2], label=r"$R / (aN_{a}) = \infty$" , markersize=5)
                   ]
legend_elements_ax12 = [Line2D([0], [0], marker='o',color=(1,1,1,1), markerfacecolor=m_cl[0], label=r"$R / (aN_{a})$ = " +str(ref_rrs_concave[0]), markersize=5),
                   Line2D([0], [0], marker='o', color=(1,1,1,0),markerfacecolor=m_cl[1], label=r"$R / (aN_{a})$ = " +str(ref_rrs_concave[1]), markersize=5),
                   Line2D([0], [0], marker='o',color=(1,1,1,0), markerfacecolor=m_cl[2], label=r"$R / (aN_{a}) = \infty$" , markersize=5)
                   ]

ax11.legend(handles=legend_elements_ax11,  loc='center',bbox_to_anchor=(.61,0.155))
ax12.legend(handles=legend_elements_ax12, loc='center',bbox_to_anchor=(.61,0.155))


#ax11.legend(frameon=False, loc='center',bbox_to_anchor=(.59,0.155))
#ax12.legend(frameon=False, loc='center',bbox_to_anchor=(.58,0.155))
ax11.set_xlim(1e-2, 1)
ax11.set_ylim(5e-2,3)

ax12.set_xlim(1e-2, 1)
ax12.set_ylim(5e-2,5)










############################
##### Plotting second row ###
############################





for label in ax21.get_yticklabels():
    label.set_visible(True)
for label in ax21.get_xticklabels():
    label.set_visible(True)

ax21.tick_params(
    axis='both',          # changes apply to the x-axis
    which='both',      # both major and minor ticks are affected
    bottom=True,      # ticks along the bottom edge are off
    top=False,         # ticks along the top edge are off
    labelbottom=True)  # labels along the bottom edge are off

ax21.set_xlabel(r"$h/R$")
ax21.set_ylabel(r"$(\frac{h}{a N_{a}})(\frac{\sigma w}{a} )^{-1/3}  $",labelpad=7)


epsilon=0.00000
for i in range(0,len(data)):
    if dws[i]==2.0 or dws[i]==1.2 or dws[i]==1.02 :

        sig=sigs[i]
        thickness_h=thickness[i]
        eez=eezs[i]
        hh=hhs[i]
        kk=kks[i]
        conv=convs[i]
        indices=np.arange(0,len(hh))
        


        if geos[i] == 1:

            lab="sphere "
            indices = indices[ ( (hh>=0) & (conv<1e-6) | ( (hh<0) & (-hh<1.0/(thickness_h+epsilon)) & (eez==0)  & (conv<1e-6) ) )  ]
            


        elif geos[i] == 0:

            lab="cylinder "
            indices = indices[ ( (hh>=0) & (conv<1e-6) | ( (hh<0) & (-hh<1.0/(thickness_h+epsilon)) & (eez==0)  & (conv<1e-6) ) )  ]
        

        f_hh=hh[indices]
        f_kk=kk[indices]
        f_sig=sig[indices]
        f_thickness=thickness_h[indices]

#        print( str(geos[i])+ " "+  str(dws[i])+ " "+str(np.min(f_hh))+" "+str(np.max(f_hh)) )
        y=np.power(f_sig,-1.0/3.0)*f_thickness
        if geos[i] == 1:
            x=f_thickness*f_hh
        elif geos[i] == 0:   
            x=f_thickness*2*f_hh   




        sorted_arrays = sorted(zip(x, y,hh), key=lambda x: x[0])
        x, y, hh = zip(*sorted_arrays)



#        parameters, covariance = curve_fit(poly_fit, x, y)

#        fit_x=np.arange(-1,7,0.01)
#        fit_y = poly_fit(fit_x, parameters[0],parameters[1],parameters[2],parameters[3])
        if geos[i]==0:
            line='--' 
        else:
            line='-'
        if dws[i]==1.02:
            cl=(0, 0, 1,1)
        elif dws[i]==1.2:
            cl=(0.004, 0.522, 0.039,1)
        elif dws[i]==2.0:
            cl=(1, 0.659, 0,1)


        ax21.plot(x,y,label=r"$ N_{w}/N_{a}$ = " +str(dws[i]), linestyle=line,c=cl)  


      



#ax21.legend(frameon=False, loc='center',bbox_to_anchor=(.75,0.75))
ax21.set_xlim(-1.0,5.0)

fig.text(0.15, 0.67 ,r'\bf{(a) }', horizontalalignment='left', verticalalignment='center')
fig.text(0.595, 0.67 ,r'\bf{(b) }', horizontalalignment='left', verticalalignment='center')
fig.text(0.15, 0.12 ,r'\bf{(c) }', horizontalalignment='left', verticalalignment='center')


######################
#### Printing plot ###
######################

plt.savefig("three_panel_schulz.pdf")
