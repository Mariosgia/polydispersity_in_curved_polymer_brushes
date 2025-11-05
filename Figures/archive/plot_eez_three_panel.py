import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec
from matplotlib.markers import MarkerStyle
from matplotlib import ticker as mticker
import matplotlib.ticker 
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import glob
import re
from matplotlib.ticker import FuncFormatter

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y
def custom_formatter(x, pos):
    # Check if the tick is at 0.1
    if x == 0.1:
        return ""  # Return empty string for this tick
    else:
        # Use the default formatter for other ticks
        return r"$10^{{{}}}$".format(int(np.log10(x)))


#Importing data
pattern = '../results/single_step_uniform/uniform*/runs_details.dat'

files = glob.glob(pattern)




nmin = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
nmax = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[2]) for i in files]

sorted_data = sorted(zip(nmin, files, geos), key=lambda k: k[0], reverse=True)
sorted_nmin, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_nmin), key=lambda k: k[0], reverse=True)
geos, files,nmin  = zip(*sorted_data)

nmin=np.array(nmin)
dws=1.0/3.0*(4.0-2*nmin + np.power(nmin,2))

data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]
error_percs=[i[:,16] for i in data]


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

fig.text(0.15, 0.93 ,r'\bf{(a) }', horizontalalignment='left', verticalalignment='center')
fig.text(0.622, 0.93 ,r'\bf{(b) }', horizontalalignment='left', verticalalignment='center')
fig.text(0.925, 0.48 ,r'\bf{(c) }', horizontalalignment='left', verticalalignment='center')



##### Adding plots
gs1=GridSpec(1,2,wspace = 0.34, hspace=0.0, left=.15, bottom=0.60, right=.975, top=.95)
gs2=GridSpec(1,1,wspace = 0.0, hspace=0.0, left=.15, bottom=0.10, right=.975, top=.5)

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
    label.set_visible(True)



for label in ax11.get_xticklabels():
    label.set_visible(True)
for label in ax12.get_xticklabels():
    label.set_visible(True)



ax11.set_ylabel(r"$h_{EEZ}/(aN_{a})$")
ax12.set_ylabel(r"$h_{EEZ}/h$",labelpad=-13)
ax11.set_xlabel(r"$\sigma w / a$")
ax12.set_xlabel(r"$\sigma w / a$")


for i in range(0,len(axes)):
    axes[i].set_xscale('log')
    axes[i].set_yscale('log')


ref_rrs_convex_sphere=0.1
ref_rrs_convex_cylinder=0.1

cl=[(0, 0, 1,1),(0.004, 0.522, 0.039,1),(1, 0.659, 0,1)]
pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]
j_sph=-1
j_cyl=-1
for i in range(0,len(data)):#for i in range(0,len(axes)):





    sig=sigs[i]
    thickness_h=thickness[i]
    eez=eezs[i]
    hh=hhs[i]
    kk=kks[i]
    conv=convs[i]
    error_perc=error_percs[i]
    indices=np.arange(0,len(hh))
    
    indices = indices[ (  (hh>0) & (conv<1e-6) & (eez>0) & (error_perc==0.0) )  ]

    if geos[i]==1:
        fg=1
        rr=ref_rrs_convex_sphere
        j_sph+=1
        line='solid'
    elif geos[i]==0:
        fg=2
        rr=ref_rrs_convex_cylinder
        j_cyl+=1
        line='dashed'

    lab=r'$ N_{w} /N_{a}$= ' +str(round(dws[i],2)) 
    f_hh=hh[indices]
    

    f_kk=kk[indices]
    f_sig=sig[indices]
    f_thickness=thickness_h[indices]
    f_eez=eez[indices]




    aas=np.power(fg*rr*f_hh,2)
    sig_new=np.power(aas,1.5)*f_sig
    f_eez=f_eez*np.power(aas,0.5)
    f_thickness=f_thickness*np.power(aas,0.5)

#    print(np.sort(np.array(f_hh))[20:50])
#    print(np.sort(np.array(sig_new))[20:50])
    
#            print("max A " + str(np.max(aas)) + " min A " + str(np.min(aas)))
    sorted_arrays = sorted(zip(sig_new, f_eez,f_eez/f_thickness), key=lambda sig_new: sig_new[0])
    x, y ,yy = zip(*sorted_arrays)

    x=np.array(x)
    y=np.array(y)
    yy=np.array(yy)
    if geos[i]==1:
        ax11.scatter(x,y,c=cl[j_sph],label=lab ,s=2,marker='o') 
        ax12.scatter(x,yy,c=cl[j_sph],label=lab ,s=2,marker='o') 
#    if geos[i]==0:
#        ax11.scatter(x,y,c=cl[j_cyl],label=lab,s=2, marker='^') 




xx=np.arange(0,1e4+1,0.001)
zz=np.power(xx,1.0/3.0)
ax11.plot(xx,zz,c=(1,0,0,1))
#ax12.plot(xx,zz,c=(1,0,0,1))

ax11.legend(frameon=False, loc='center',bbox_to_anchor=(.60,0.14))
#ax12.legend(frameon=False, loc='center',bbox_to_anchor=(.58,0.155))
ax11.set_xlim(1e-2, 1)
ax12.set_xlim(1e-2, 1)
ax11.set_ylim(1e-3, 1)
ax12.set_ylim(0.5, 1)

x_major = matplotlib.ticker.LogLocator(base = 10.0, numticks = 4)
ax11.xaxis.set_major_locator(x_major)
ax12.xaxis.set_major_locator(x_major)
x_minor = matplotlib.ticker.LogLocator(base = 10.0, subs = np.arange(1.0, 10.0) * 0.1, numticks = 10)
ax11.xaxis.set_minor_locator(x_minor)
ax11.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax12.xaxis.set_minor_locator(x_minor)
ax12.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

y_major = matplotlib.ticker.LogLocator(base = 10.0, numticks = 5)
ax11.yaxis.set_major_locator(y_major)
y_major = matplotlib.ticker.LogLocator(base = 10.0, numticks = 1)
ax12.yaxis.set_major_locator(y_major)

y_minor = matplotlib.ticker.LogLocator(base = 10.0, subs = np.arange(1e-3, 10.0) * 0.1, numticks = 10)
ax11.yaxis.set_minor_locator(y_minor)
ax11.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax12.yaxis.set_minor_locator(y_minor)
ax12.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


#ax12.set_yticks([0.01,1])

# Apply the custom formatter to the y-axis
ax12.yaxis.set_major_formatter(FuncFormatter(custom_formatter))

# Now set your ticks
ax12.set_yticks([0.01, 0.1, 1])

#########################
## Printing second row ##
#########################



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

ax21.set_xlabel(r"$h_{EEZ}/R$")
ax21.set_ylabel(r"$(\frac{h_{EEZ}}{a N_{a}})(\frac{\sigma w}{a} )^{-1/3}  $",labelpad=2)



for i in range(0,len(data)):
  


    sig=sigs[i]
    thickness_h=thickness[i]
    eez=eezs[i]
    hh=hhs[i]
    kk=kks[i]
    conv=convs[i]
    error_perc=error_percs[i]
    indices=np.arange(0,len(hh))
    
    indices = indices[ (  (hh>0) & (conv<1e-6) & (eez>0) & (error_perc==0.0) )  ]

    if geos[i]==1:
        fg=1
        rr=ref_rrs_convex_sphere
        j_sph+=1
        line='solid'
    elif geos[i]==0:
        fg=2
        rr=ref_rrs_convex_cylinder
        j_cyl+=1
        line='dashed'

    lab=r'$ N_{w} /N_{a}$= ' +str(round(dws[i],2)) 
    f_hh=hh[indices]
    

    f_kk=kk[indices]
    f_sig=sig[indices]
    f_thickness=thickness_h[indices]
    f_eez=eez[indices]
        

      
    y=np.power(f_sig,-1.0/3.0)*f_eez
    if geos[i] == 1:
        x=f_eez*f_hh
    elif geos[i] == 0:   
        x=f_eez*2*f_hh   




    sorted_arrays = sorted(zip(x, y,hh), key=lambda x: x[0])
    x, y, hh = zip(*sorted_arrays)


    if geos[i]==0:
        line='--' 
    else:
        line='-'

    if round(dws[i],2)==1.0:
        cl=(0, 0, 1,1)
    elif round(dws[i],2)==1.05:
        cl=(0.004, 0.522, 0.039,1)
    elif round(dws[i],2)==1.1:
        cl=(1, 0.659, 0,1)

    if geos[i] == 1:
        ax21.scatter(x,y,label=r"$ N_{w}/N_{a}$ = " +str(round(dws[i],2)),c=cl,s=1, marker='o')  
#        ax21.scatter(f_thickness*f_hh,np.power(f_sig,-1.0/3.0)*f_thickness,label=r"$ N_{w}/N_{a}$ = " +str(round(dws[i],2)),c=cl,s=0.5, marker='^')  
#    if geos[i] == 0:
#        ax21.scatter(x,y,label=r"$ N_{w}/N_{a}$ = " +str(round(dws[i],2)),c=cl,s=0.8, marker='^')  

      



#ax21.legend(frameon=False, loc='center',bbox_to_anchor=(.82,0.15))
ax21.set_xlim(0,5.0)






######################
#### Printing plot ###
######################

plt.savefig("eez_three_panel.pdf")


