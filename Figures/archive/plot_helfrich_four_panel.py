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






width = 3.5  
#height = width/1.4
height = width/1.06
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
gs1=GridSpec(2,2,wspace = 0.4, hspace=0.4, left=.14, bottom=0.12, right=.98, top=.98)
#gs2=GridSpec(1,2,wspace = 0.12, hspace=0, left=.14, bottom=0.12, right=.98, top=.435)

ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])
ax21 = plt.subplot(gs1[1,0])
ax22 = plt.subplot(gs1[1,1])




#Importing data
pattern = '../results/schulz_zimm/schulz*/runs_details.dat'

files = glob.glob(pattern)

#mono='../results/schulz_zimm/uniform_dw_1_geo_1_sol_1_extra/runs_details.dat'
#files.append(mono)



rang=0.1 #Range of value -rang to rang of H values used for fitting
hh_rang=np.arange(-rang,rang+0.005,0.005)

hh1=np.array([0.1,0.05,0,-0.1,1])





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

ax21.set_xlabel(r"$N_{w} / N_{a}$")
ax21.set_ylabel(r"$\sigma w/a$")


sigmas=np.arange(1,10.05,0.5)
mindw=1.9
maxdw=2.0

chosen_dw=2.0
chosen_sig=5.0

contour_cl=(0.95, 0.95, 0.95,1)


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

lower_bounds = [-np.inf, -np.inf, 0]  # Lower bounds for each parameter
upper_bounds = [np.inf, np.inf, np.inf]  # Upper bounds for each parameter
bounds = (lower_bounds, upper_bounds)

for i in range(0,len(data)):

    if (dws[i]<=maxdw and dws[i]>=mindw ) and (geos[i]==1) :  #
        
        if dws[i]==1.2 or dws[i]==1.02 :
            continue
        sig=sigs[i]
        thickness_h=thickness[i]
        free_energy=free_energies[i]
        eez=eezs[i]
        hh=hhs[i]
        kk=kks[i]
        conv=convs[i]
        indices=np.arange(0,len(hh))

        if dws[i]==chosen_dw:
            indices_all = indices[ (( (hh>=0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) ) ] 
            hh_all=hh[indices_all]
            free_energy_all=free_energy[indices_all]
            sig_all=sig[indices_all]



        common_elements = [any(np.isclose(elem, hh_rang, atol=1e-6)) for elem in hh]
        indices = indices[ (( (hh>=0) & (conv<1e-6) ) | ( (hh<0.0) & (-hh<1.0/(thickness_h)) & (eez==0)  & (conv<1e-6) ) ) & (common_elements)  ] #Rejecting unconverged/incorrect data
           
        

        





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
            y=f_free_energy*np.power(aas,2.5)
            
            if geos[i]==1:
                dw_sphere.append(dws[i])
                sig_sphere.append(sig_temp)


                parameters, covariance = curve_fit(sphere_fit, hhaNa, y,maxfev=100000,bounds=bounds,ftol=1e-6, xtol=1e-6)

                std_par.append(np.sqrt(np.diag(covariance)))
                
                if dws[i]==chosen_dw and sig_temp==chosen_sig:
                    aas_all=np.power(sig_temp/sig_all,2.0/3.0)
                    hhaNa_all=hh_all*np.power(1.0/aas_all,0.5)
                    y_all=free_energy_all*np.power(aas_all,2.5)
                    ax22.scatter(hhaNa_all[::5],y_all[::5],s=0.1)
                    xx=np.arange(-1,1+0.01,0.01)
                    yy=sphere_fit(xx,parameters[0],parameters[1],parameters[2])
                    lab=r'$ N_{w}/N_{a} = $ '+str(dws[i]) + r' $\sigma w /a =$  '+str(sig_temp) 
                    ax22.plot(xx,yy)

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
z3=np.array(co_sphere)
zzs=[z1,z2,z3]

ZZs_inter=[]

# Extrapolation point
x_extrapolate = 1.01  # Extrapolation x value
y_extrapolate = 1.01  # Extrapolation y value

for i in range(0,len(zzs)):


    z=zzs[i]


    X, Y = np.meshgrid(x, y)
    x_interp = np.linspace(1, 2.0, 100)
    y_interp = np.linspace(min(y), max(y), 100)
    X_interp, Y_interp = np.meshgrid(x_interp, y_interp)
    Z_interp = griddata((x, y), z, (X_interp, Y_interp), method='linear')


#    print(Z_interp[x_interp==1])
   
    ZZs_inter.append(Z_interp)



#    X_extrapolate, Y_extrapolate = np.meshgrid(x_extrapolate, y_extrapolate)

#    # Interpolate at the extrapolation point
#    z_extrapolated = griddata((x_extended, y_extended), z_extended, (x_extrapolate, y_extrapolate), method='cubic')
##    z_extrapolated = griddata((x, y), z, (X_extrapolate, Y_extrapolate), method='linear')

#    print(z_extrapolated)

heatmap1 = ax11.imshow(ZZs_inter[0], extent=(0.9, 2, min(y), max(y)), origin='lower', aspect='auto', cmap='viridis',vmin=0, vmax=3)
heatmap2 = ax12.imshow(ZZs_inter[1], extent=(0.9, 2, min(y), max(y)), origin='lower', aspect='auto', cmap='viridis',vmin=0, vmax=35)
heatmap3 = ax21.imshow(ZZs_inter[2], extent=(0.9, 2, min(y), max(y)), origin='lower', aspect='auto', cmap='viridis',vmin=4, vmax=14)

plt.colorbar(heatmap1, ax=ax11, ticks=[0, 1, 2,3])
plt.colorbar(heatmap2, ax=ax12)
plt.colorbar(heatmap3, ax=ax21)

#print(min(z1))
#print(min(z2))
#print(min(z3))

#print(max(z1))
#print(max(z2))
#print(max(z3))

contour_levels=[0.1,0.5,1.2,2.0]
contour=ax11.contour(x_interp, y_interp, ZZs_inter[0], levels=contour_levels, colors=contour_cl,linewidths=1,extent=(0.9, 2, min(y), max(y)))
ax11.clabel(contour, contour_levels,inline_spacing=0, inline=True, fmt='%1.1f', fontsize=7)

contour_levels=[1,5,10,20]
contour=ax12.contour(x_interp, y_interp, ZZs_inter[1], levels=contour_levels, colors=contour_cl,linewidths=1,extent=(0.9, 2, min(y), max(y)))
ax12.clabel(contour, contour_levels,inline_spacing=0, inline=True, fmt='%1.1f', fontsize=7)

contour_levels=[6,7,8,10]
contour=ax21.contour(x_interp, y_interp, ZZs_inter[2], levels=contour_levels, colors=contour_cl,linewidths=1,extent=(0.9, 2, min(y), max(y)))
ax21.clabel(contour, contour_levels, inline_spacing=0,inline=True, fmt='%1.1f', fontsize=7)

ax11.set_xticks(np.arange(1,maxdw+.05,0.25))
ax12.set_xticks(np.arange(1.,maxdw+.05,0.25))
ax21.set_xticks(np.arange(1.,maxdw+.05,0.25))

ax11.set_xlim(1, maxdw)
ax12.set_xlim(1, maxdw)
ax21.set_xlim(1, maxdw)


ax22.set_xlabel(r"$(aN_{a})/R$")
ax22.set_ylabel(r"$Fw/(k_{B}T(aN_{a}))$")


#ax11.set_xlim(1.02, 1.1)
#ax12.set_xlim(1.02, 1.1)
#ax21.set_xlim(1.02, 1.1)

#ax11.set_title(r"$\kappa w/(k_{B}T(aN_{a})^{3})$")
#ax12.set_title(r"$\Bar{\kappa} w/(k_{B}T(aN_{a})^{3})$")
#ax21.set_title(r"$c_{0}(aN_{a})$")

ax11.set_xlabel(r"$N_{w}/N_{a}$")
ax12.set_xlabel(r"$N_{w}/N_{a}$")
ax11.set_ylabel(r"$\sigma w / a$")

######################
#### Printing plot ###
######################

plt.savefig("sig_vs_dw_heat_plot_four_panel.pdf")
