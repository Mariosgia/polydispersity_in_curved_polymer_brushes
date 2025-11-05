import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec
from matplotlib.markers import MarkerStyle
from matplotlib import ticker as mticker
from matplotlib.ticker import LogLocator, MultipleLocator
import glob
import re

width = 3.5  
height = width/1.4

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
gs1=GridSpec(1,1,wspace = 0.2, hspace=0., left=.13, bottom=0.15, right=.95, top=.95)

ax11 = plt.subplot(gs1[0,0])
#ax12 = plt.subplot(gs1[0,1])
axes=[ax11]


ax11.set_ylabel(r"$h_{EEZ}/h$")

#ax12.set_xlabel(r"$h*H$")
ax11.set_xlabel(r"$h*H$")



for label in ax11.get_yticklabels():
    label.set_visible(True)
#for label in ax12.get_yticklabels():
#    label.set_visible(False)


for label in ax11.get_xticklabels():
    label.set_visible(True)
#for label in ax12.get_xticklabels():
#    label.set_visible(True)

#Importing data
files_sim_sph='../results/melt_comparison/uniform_nmin_0.9999_nmax_1.0001_geo_1_sol_0/runs_details.dat'
files_sim_cyl='../results/melt_comparison/uniform_nmin_0.9999_nmax_1.0001_geo_0_sol_0/runs_details.dat'

files_dim_sph='../results/melt_comparison/dimitryev_results/zQhSummary_sphere.dat'
files_dim_cyl='../results/melt_comparison/dimitryev_results/zQhSummary_cylinder.dat'

cyl_files=[files_sim_cyl,files_dim_cyl]
sph_files=[files_sim_sph,files_dim_sph]




sm=10
pl_cl=[(1, 0.659, 0,1),(0.004, 0.522, 0.039,1)]
mm=['o','^']
for i in range(0,2):

    if i==0:
        files=sph_files
    else:
        files=cyl_files
        
    
    data_sim=np.loadtxt(files[0],skiprows=0)
    data_dim=np.loadtxt(files[1],skiprows=0)

    hhs=data_sim[:,13]
    thickness=data_sim[:,1]
    eez=data_sim[:,2]
    conv=data_sim[:,8]


    hhs=hhs[( (conv<1e-6) & (eez>0))]
    thickness=thickness[( (conv<1e-6) & (eez>0))]
    eez=eez[( (conv<1e-6) & (eez>0))]

    x=hhs*thickness
    y=eez/thickness

    sorted_data = sorted(zip(x, y), key=lambda k: k[0], reverse=False)
    x, y = zip(*sorted_data)

    
    ax11.scatter(x,y,c=pl_cl[0],s=sm,marker=mm[i])

    hH=data_dim[:,0]
    eez=data_dim[:,2]
    thickness=data_dim[:,3]

    x=hH
    y=eez/thickness

    sorted_data = sorted(zip(x, y), key=lambda k: k[0], reverse=False)
    x, y = zip(*sorted_data)


    if i==1:
        x=x[::10]
        y=y[::10]
       

    ax11.scatter(x,y,c=pl_cl[1],s=sm,marker=mm[i])



#ax11.legend(frameon=False, loc='center',bbox_to_anchor=(.58,0.12))
#ax12.legend(frameon=False, loc='center',bbox_to_anchor=(.58,0.12))





#ax11.tick_params(
#    axis='both',          # changes apply to the x-axis
#    which='both',      # both major and minor ticks are affected
#    bottom=True,      # ticks along the bottom edge are off
#    top=False,         # ticks along the top edge are off
#    labelbottom=True)  # labels along the bottom edge are off



ax11.set_xlim(0, 2)
#ax12.set_xlim(0, 2)
#ax11.set_ylim(5e-2,5)

#ax12.set_xlim(1e-2, 30)
#ax12.set_ylim(5e-2,5)


######################
#### Printing plot ###
######################

plt.savefig("melt_comparison.pdf")
