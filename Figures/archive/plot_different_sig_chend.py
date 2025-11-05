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

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y


#Plotting parameters
width = 3.5  
#height = width/1.4
height = width/1.4
fig = plt.figure(constrained_layout=False, dpi=300)
fig.set_size_inches(width, height)


plt.rc('font', family='sans-serif', size=8)
plt.rc('text', usetex=True)
plt.rc('mathtext',fontset='dejavusans')
plt.rc('xtick', labelsize=8)
plt.rc('ytick', labelsize=8)
plt.rc('axes', labelsize=8)
plt.rc('legend', fontsize=5.,fancybox=False, framealpha=0.0)
plt.rc('axes', linewidth=0.5)
plt.rc("savefig", dpi=300)
plt.rc("lines", linewidth=1., markersize=3, markeredgewidth=2.5)
mpl.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}\usepackage{amssymb}\usepackage{stmaryrd}\usepackage{sfmath}'


##### Adding plots
gs1=GridSpec(2,3,wspace = 0.29, hspace=0.26, left=.1, bottom=0.15, right=.97, top=.98)


ax11 = plt.subplot(gs1[0,0])
ax12 = plt.subplot(gs1[0,1])
ax13 = plt.subplot(gs1[0,2])

ax21 = plt.subplot(gs1[1,0],sharex=ax11)
ax22 = plt.subplot(gs1[1,1],sharex=ax12)
ax23 = plt.subplot(gs1[1,2],sharex=ax13)

axes=[ax11,ax21,ax12,ax22,ax13,ax23]




ax11.set_ylabel(r"$\epsilon(z)(aN_{a})/\sigma$")
ax21.set_ylabel(r"$\epsilon(z)(aN_{a})/\sigma$")

ax21.set_xlabel(r"$z / (aN_{a})$")
ax22.set_xlabel(r"$z / (aN_{a})$")
ax23.set_xlabel(r"$z / (aN_{a})$")



#Importing data
files_dw_20_properties= '../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_*/properties.dat' 
files_dw_12_properties= '../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_*/properties.dat'
files_dw_102_properties= '../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_*/properties.dat'

files_dw_20_details= '../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/H_*/details.dat'
files_dw_12_details= '../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/H_*/details.dat'
files_dw_102_details= '../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/H_*/details.dat'

files_properties=[files_dw_20_properties,files_dw_12_properties,files_dw_102_properties]
files_details=[files_dw_20_details,files_dw_12_details,files_dw_102_details]

run_details_dw_20="../results/schulz_zimm/schulz_dw_2.0_geo_1_sol_1/runs_details.dat"
run_details_dw_12="../results/schulz_zimm/schulz_dw_1.2_geo_1_sol_1/runs_details.dat"
run_details_dw_102="../results/schulz_zimm/schulz_dw_1.02_geo_1_sol_1/runs_details.dat"

run_details_names=[run_details_dw_20,run_details_dw_12,run_details_dw_102]

chosen_sig_convex=[0.05,0.5,1]
chosen_sig_concave=[0.002,0.02,0.2]


rr_ref_convex=0.1 #Reference rr
rr_ref_concave=-2 #Reference rr

pl_cl=[(0, 0, 1,0.7),(0.004, 0.522, 0.039,0.7),(1, 0.659, 0,0.7)]

for i in range(0,3):

    #We need to find first the file from available data which is closer to chosen_sig_* 
    data_run_details_nam=run_details_names[i]
    data_run_details=np.loadtxt(data_run_details_nam,skiprows=1)

    sigs_run_details=data_run_details[:,0]
    hhs_run_details=data_run_details[:,13]
    kks_run_details=data_run_details[:,14]
    conv=data_run_details[:,8]
    eez=data_run_details[:,2]
    
    sigs_run_details=sigs_run_details[(hhs_run_details!=0) & (conv<1e-6)] #Removing H=0 case
    kks_run_details=kks_run_details[(hhs_run_details!=0)& (conv<1e-6)]
    hhs_run_details=hhs_run_details[(hhs_run_details!=0)& (conv<1e-6)]

    
    aas_convex=np.power(rr_ref_convex*hhs_run_details[(hhs_run_details>0)],2.0)
    sig_convex=np.power(aas_convex,1.5)*sigs_run_details[(hhs_run_details>0)]

    aas_concave=np.power(rr_ref_concave*hhs_run_details[(hhs_run_details<0)],2.0)
    sig_concave=np.power(aas_concave,1.5)*sigs_run_details[(hhs_run_details<0)]

    hh_chosen_convex=[]
    hh_chosen_concave=[]
    for j in range(0,3):
    
        difference_convex=np.absolute(sig_convex- chosen_sig_convex[j])
        difference_concave=np.absolute(sig_concave- chosen_sig_concave[j])
        ind_convex=np.argmin(difference_convex) 
        ind_concave=np.argmin(difference_concave)                       
        hh_chosen_convex.append(hhs_run_details[(hhs_run_details>0)][ind_convex])
        hh_chosen_concave.append(hhs_run_details[(hhs_run_details<0)][ind_concave])
#        print("chosen- convex " + str(chosen_sig_convex[j]))
#        print("Unscaled H: " +str(hh_chosen_convex[j])+"  sigma w/a : " +str(sig_convex[ind_convex]))
#        print("Unscaled H: " +str(hh_chosen_concave[j])+" sigma w/a: " +str(sig_concave[ind_concave]))


    files_prop = glob.glob(files_properties[i])
    files_deta = glob.glob(files_details[i])




    hhs = np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[3]) for i in files_deta])
    kks = np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[4]) for i in files_deta])


#    #Indices of chosen hhs
   
    hh_chosen_convex_values=[]
    hh_chosen_concave_values=[]
    files_prop_chosen_convex=[]
    files_prop_chosen_concave=[]
    files_details_chosen_convex=[]
    files_details_chosen_concave=[]
    for j in range(0,3):
        difference_convex=np.absolute(hhs-hh_chosen_convex[j])
        difference_concave=np.absolute(hhs-hh_chosen_concave[j])
        ind_convex=np.argmin(difference_convex) 
        ind_concave=np.argmin(difference_concave)
        hh_chosen_convex_values.append(hhs[ind_convex])
        hh_chosen_concave_values.append(hhs[ind_concave])
        files_prop_chosen_convex.append(files_prop[ind_convex])
        files_prop_chosen_concave.append(files_prop[ind_concave])
        files_details_chosen_convex.append(files_deta[ind_convex])
        files_details_chosen_concave.append(files_deta[ind_concave])

        print(files_prop_chosen_convex[j])
        print(files_prop_chosen_concave[j])

        hh_convex=hh_chosen_convex_values[j]
        hh_concave=hh_chosen_concave_values[j]

        data_prop_convex=np.loadtxt(files_prop_chosen_convex[j],skiprows=1)
        data_details_convex=np.loadtxt(files_details_chosen_convex[j],skiprows=1)

        data_prop_concave=np.loadtxt(files_prop_chosen_concave[j],skiprows=1)
        data_details_concave=np.loadtxt(files_details_chosen_concave[j],skiprows=1)

        sig_convex=data_details_convex[0]
        sig_concave=data_details_concave[0]

        z_convex=data_prop_convex[:,2]
        z_concave=data_prop_concave[:,2]

        eps_convex=data_prop_convex[:,8]
        eps_concave=data_prop_concave[:,8]




        aa_convex=np.power(rr_ref_convex*hh_convex,2.0)
        sig_convex_real=np.power(aa_convex,1.5)*sig_convex
        
        aa_concave=np.power(rr_ref_concave*hh_concave,2.0)
        sig_concave_real=np.power(aa_concave,1.5)*sig_concave

        x_convex=z_convex*np.power(aa_convex,0.5)
        y_convex=eps_convex/sig_convex/np.power(aa_convex,0.5)

        x_concave=z_concave*np.power(aa_concave,0.5)
        y_concave=eps_concave/sig_concave/np.power(aa_concave,0.5)

        ax_convex=axes[2*i]
        ax_concave=axes[2*i+1]

        round_num=3
        if j==2:
            round_num=1
        lab_convex=r'$\sigma w / a$ = ' +str(round(sig_convex_real,round_num))

        lab_concave=r'$\sigma w / a$ = ' +str(round(sig_concave_real,round_num))



        ax_convex.plot(x_convex,y_convex,label=lab_convex,linestyle='-',c=pl_cl[j])
        ax_concave.plot(x_concave,y_concave,label=lab_concave,linestyle='-',c=pl_cl[j])





#ax11.set_xticks(np.arange(0,2.5,1.0))
ax11.set_yticks(np.arange(0,8,2))

#ax12.set_xticks(np.arange(0,1.5,0.5))
ax12.set_yticks(np.arange(0,7,2))

#ax13.set_xticks(np.arange(0,1.0,0.25))
ax13.set_yticks(np.arange(0,12,2))

ax21.set_xticks(np.arange(0,2.0,0.5))
ax22.set_xticks(np.arange(0,1,0.2))
ax23.set_xticks(np.arange(0,0.7,0.2))

ax11.tick_params(axis='x', labelbottom=False)  # Hide x-axis labels
ax12.tick_params(axis='x', labelbottom=False)  # Hide x-axis labels
ax13.tick_params(axis='x', labelbottom=False)  # Hide x-axis labels

ax21.set_yticks(np.arange(0,8,2))
ax22.set_yticks(np.arange(0,14,4))
ax23.set_yticks(np.arange(0,14,4))

ax11.legend(frameon=False,loc='center',bbox_to_anchor=(.55,0.8))
ax21.legend(frameon=False,loc='center',bbox_to_anchor=(.535,0.8))
ax11.set_xlim(0,1.5)
ax13.set_xlim(0,0.6)
ax13.set_ylim(0,10)
ax11.set_ylim(0,6)
ax21.set_xlim(0,1.5)
ax22.set_xlim(0,0.8)
ax12.set_xlim(0,0.8)
ax23.set_xlim(0,0.6)
ax21.set_ylim(0,6)
ax22.set_ylim(0,14)
ax23.set_ylim(0,14)


######################
#### Printing plot ###
######################

plt.savefig("multi_plot_different_sig_chend.pdf")
