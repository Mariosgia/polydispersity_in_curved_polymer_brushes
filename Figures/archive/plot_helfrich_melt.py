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
from scipy.interpolate import griddata
from scipy.optimize import least_squares




def cylinder_fit(x,ben_mod,co):
    y = ben_mod/2.0*(2.0*x-co)**2
    return y

def sphere_fit(x,ben_mod,gau_mod,co):
    y = ben_mod/2.0*(2.0*x-co)**2+gau_mod*x**2
    return y

def sphere_fit_residuals(params, x, y_actual):
    ben_mod, gau_mod, co = params
    y_predicted = sphere_fit(x, ben_mod, gau_mod, co)
    residuals = y_predicted - y_actual
    return residuals

#Importing data
pattern = '../results/melt_poly/schulz*/runs_details.dat'
files = glob.glob(pattern)

rang=0.1 #Range of value -rang to rang of H values used for fitting


dws = [float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[0]) for i in files]
geos = [int(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[1]) for i in files]

sorted_data = sorted(zip(dws, files, geos), key=lambda k: k[0], reverse=True)
sorted_dws, sorted_files, sorted_geos = zip(*sorted_data)

sorted_data = sorted(zip(sorted_geos, sorted_files, sorted_dws), key=lambda k: k[0], reverse=True)
geos, files,dws  = zip(*sorted_data)



data=[np.loadtxt(i,skiprows=1) for i in files]
sigs=[i[:,0] for i in data]
thickness=[i[:,1] for i in data]
free_energies=[i[:,5] for i in data]
eezs=[i[:,2] for i in data]
convs=[i[:,8] for i in data]
hhs=[i[:,13] for i in data]
kks=[i[:,14] for i in data]



width = 3.5  
#height = width/1.4
height = width/1.2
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
gs1=GridSpec(1,2, left=.00, bottom=0.0, right=1, top=.98)


ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])




axes=[ax11,ax12]

for label in ax11.get_yticklabels():
    label.set_visible(True)
for label in ax12.get_yticklabels():
    label.set_visible(False)


for label in ax11.get_xticklabels():
    label.set_visible(True)
for label in ax12.get_xticklabels():
    label.set_visible(True)



#ax11.tick_params(
#    axis='both',          # changes apply to the x-axis
#    which='both',      # both major and minor ticks are affected
#    bottom=True,      # ticks along the bottom edge are off
#    top=False,         # ticks along the top edge are off
#    labelbottom=True)  # labels along the bottom edge are off

ax11.set_ylabel(r"$\sigma w/a$")

ax12.set_xlabel(r"$N_{w} / N_{a}$")
ax11.set_xlabel(r"$N_{w} / N_{a}$")




sigmas=np.arange(0.5,20.05,0.5)

#print(sigmas)

cl=[(0, 0, 1,1),(0.004, 0.522, 0.039,1),(1, 0.659, 0,1)]
pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]

ben_mod_cyl=[]
co_cyl=[]
ben_mod_sphere=[]
gau_mod=[]
co_sphere=[]
dw_sphere=[]
dw_cyl=[]
sig_sphere=[]
sig_cyl=[]
std_par=[]
for i in range(0,len(data)):

    if (dws[i]<2.2) :  #

        sig=sigs[i]
        thickness_h=thickness[i]
        free_energy=free_energies[i]
        eez=eezs[i]
        hh=hhs[i]
        kk=kks[i]
        conv=convs[i]
        indices=np.arange(0,len(hh))

        indices = indices[ (( (hh>0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) )  ] #Rejecting unconverged/incorrect data
           
        
        



        f_hh=hh[indices]
        f_free_energy=free_energy[indices]
        f_kk=kk[indices]
        f_sig=sig[indices]
        f_thickness=thickness_h[indices]

        #Applying cut for the values needed to be used
        f_kk=f_kk[(f_hh<=rang) & (f_hh>=-rang)]
        f_sig=f_sig[(f_hh<=rang) & (f_hh>=-rang)]
        f_thickness=f_thickness[(f_hh<=rang) & (f_hh>=-rang)]
        f_free_energy=f_free_energy[(f_hh<=rang) & (f_hh>=-rang)]
        f_hh=f_hh[(f_hh<=rang) & (f_hh>=-rang)]

     
       
        print("dw " +str(dws[i]) + " geo " +str(geos[i]))
        for j in range(0,len(sigmas)):

            sig_temp=sigmas[j]
#            print(sig_temp)
            aas=np.power(sig_temp/f_sig,2.0/3.0)
            hhaNa=f_hh*np.power(1.0/aas,0.5)
            y=f_free_energy*np.power(aas,1.5)
            
            if geos[i]==1:
                dw_sphere.append(dws[i])
                sig_sphere.append(sig_temp)
                if dws[i]<1.2 and dws[i]>1.1:
                    initial_guess=[0.01,0.2,1000]
                elif dws[i]>=1.2 :
                    initial_guess=[0.1,0.2,100]
                elif dws[i]<=1.1 and dws[i]>1.05  :
                    initial_guess=[0.5,0.5,500]
                elif dws[i]<=1.05 and dws[i]>1.00  :
                    initial_guess=[1,0.5,-1000]
                parameters, covariance = curve_fit(sphere_fit, hhaNa, y,p0=initial_guess,maxfev=5000)


#                pa=1
#                if abs(np.sqrt(np.diag(covariance))[pa]/parameters[pa])*100>5:
#                    print("dw " +str(dws[i]) + " geo " +str(geos[i])+ " sig " +str(sig_temp))
#                    print("std of param / param % " +str(abs(np.sqrt(np.diag(covariance))[pa]/parameters[pa])*100))

                std_par.append(np.sqrt(np.diag(covariance)))


                ben_mod_sphere.append(parameters[0])
                gau_mod.append(parameters[1])
                co_sphere.append(parameters[2])
#                if sig_temp==1.0:
#                    print(parameters)
#            elif geos[i]==0:
#                dw_cyl.append(dws[i])
#                sig_cyl.append(sig_temp)
#                parameters, covariance = curve_fit(cylinder_fit, hhaNa, y)
#                ben_mod_cyl.append(parameters[0])
#                co_cyl.append(parameters[1])
        
#std_par=np.array(std_par)
#print("Max error" , np.max(std_par))
x=np.array(dw_sphere)
y=np.array(sig_sphere)
z1=np.array(ben_mod_sphere)
z2=np.array(gau_mod)

#Linear interpolation via griddata method of scipy 
X, Y = np.meshgrid(x, y)
x_interp = np.linspace(min(x), max(x), 100)
y_interp = np.linspace(min(y), max(y), 100)
X_interp, Y_interp = np.meshgrid(x_interp, y_interp)
Z1_interp = griddata((x, y), z1, (X_interp, Y_interp), method='linear')
Z2_interp = griddata((x, y), z2, (X_interp, Y_interp), method='linear')
fig, (ax11, ax12) = plt.subplots(1, 2, figsize=(10, 4))
heatmap1 = ax11.imshow(Z1_interp, extent=(min(x), max(x), min(y), max(y)), origin='lower', aspect='auto', cmap='viridis')
heatmap2 = ax12.imshow(Z2_interp, extent=(min(x), max(x), min(y), max(y)), origin='lower', aspect='auto', cmap='viridis')


plt.colorbar(heatmap1, ax=ax11)
plt.colorbar(heatmap2, ax=ax12)






ax11.set_xlim(1.02, 2)
ax12.set_xlim(1.02, 2)

ax11.set_xticks(np.arange(1.05,2.05,0.1))
ax12.set_xticks(np.arange(1.05,2.05,0.1))

ax11.set_title(r"$\kappa w/(k_{B}T(aN_{a})^{3})$")
ax12.set_title(r"$\Bar{\kappa} w/(k_{B}T(aN_{a})^{3})$")

ax11.set_xlabel(r"$N_{w}/N_{a}$")
ax12.set_xlabel(r"$N_{w}/N_{a}$")
ax11.set_ylabel(r"$\sigma w / a$")

######################
#### Printing plot ###
######################

plt.savefig("sig_vs_dw_heat_plot_melt.pdf")
