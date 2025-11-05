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
from mpl_toolkits.axes_grid1.inset_locator import inset_axes,Bbox
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from matplotlib.cbook import get_sample_data
from matplotlib.image import AxesImage

def poly_fit(x, a,b,c,d ):
    y = a+b*x+c*x*x+d*x*x*x
    return y


#Plotting parameters
width = 3.4  
#height = width/1.4
height = width/1.4
fig = plt.figure(constrained_layout=False, dpi=300)
fig.set_size_inches(width, height)

#Colors

nn_col=256.0
cl_blue=(0,0,1,0.7)
cl_orange=(1, 0.659, 0,1)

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
#gs1=GridSpec(1,1,wspace = 0.0, hspace=0.0, left=.20, bottom=0.30, right=0.95, top=0.95)
gs1=GridSpec(1,1,wspace = 0.0, hspace=0.0, left=.12, bottom=0.16, right=0.975, top=0.95)
#ax11 = plt.subplot(gs1[0,0])

ax12 = plt.subplot(gs1[0,0])


axes=[ax12]

ax12.set_ylabel(r"$\epsilon(z)(aN_{a})/\sigma$")
ax12.set_xlabel(r"$z / (aN_{a})$")


#Importing image
png_file_path = '/uni-mainz.de/homes/mgiannak/Desktop/Seafile/Seafile/My Library/PhD/poly_in_curved_brushes/polydispersity-in-curved-substrates-sst/Figures/eez_diagram.png'

with get_sample_data(png_file_path) as file:
    png_image = plt.imread(file)


# Display the PNG image as the first plot

#ax11.imshow(png_image)
#ax11.set_axis_off()









#Importing data

files_properties_double= '../results/double_step/uniform*/H_*/properties.dat' 
files_details_double= '../results/double_step/uniform*/H_*/details.dat'
run_details_double="../results/double_step/uniform_n0_0.29_n1_0.91_n2_1.28_small_0.00_geo_1_sol_1/runs_details.dat"

files_properties=[files_properties_double]
files_details=[files_details_double]
run_details_names=[run_details_double]



#Inset axes distribution
distribution_data="../results/double_step/test_distribution_only_for_plotting.dat"
#bbox = Bbox.from_bounds(0.6, 0.2, 0.25, 0.25)  # (x, y, width, height)
inset_axes = inset_axes(ax12,width="100%", height="100%", loc='upper left',
                   bbox_to_anchor=(0.05,1-0.5,.48,.48), bbox_transform=ax12.transAxes)
data_distr=np.loadtxt(distribution_data)
nn=data_distr[:,0]
prob=data_distr[:,2]


n_first_step=nn[nn<0.3]
prob_first_step=prob[nn<0.3]

print(np.trapz(prob_first_step, n_first_step))
n_second_step=nn[nn>0.3]
prob_second_step=prob[nn>0.3]

inset_axes.plot(n_first_step, prob_first_step,c=cl_orange,linewidth=2.0)
inset_axes.plot(n_second_step, prob_second_step,c=cl_blue,linewidth=2.0)

inset_axes.set_xlabel(r'$N/N_{a}$',labelpad=-2.7)
inset_axes.set_ylabel(r'$P(N/N_{a})$',labelpad=-2.7)


#inset_axes.set_xticks(np.arange(0,2.0,0.5))
#inset_axes.set_yticks(np.arange(0,3,1))

inset_axes.set_xticks([])
inset_axes.set_yticks([])



chosen_rrs_convex=[0.1]
sig_ref_convex=1.0 #Reference sigma

for i in range(0,1):

    #We need to find first the file from available data which is closer to chosen_rrs_* 
    data_run_details_nam=run_details_names[i]
    data_run_details=np.loadtxt(data_run_details_nam,skiprows=1)

    sigs_run_details=data_run_details[:,0]
    hhs_run_details=data_run_details[:,13]
    kks_run_details=data_run_details[:,14]
    conv=data_run_details[:,8]
    eez=data_run_details[:,2]
    error_perc=data_run_details[:,16]

    sigs_run_details=sigs_run_details[(hhs_run_details!=0) & (conv<1e-6) & (error_perc==0)] #Removing H=0 case
    kks_run_details=kks_run_details[(hhs_run_details!=0) & (conv<1e-6) & (error_perc==0)]
    hhs_run_details=hhs_run_details[(hhs_run_details!=0) & (conv<1e-6) & (error_perc==0)]

    
    aas_convex=np.power(sig_ref_convex/sigs_run_details,2.0/3.0)
    rrs_convex=np.power(aas_convex,0.5)/(hhs_run_details)



    hh_chosen_convex=[]

    for j in range(0,1):
        difference_convex=np.absolute(rrs_convex-  chosen_rrs_convex[j])
        ind_convex=np.argmin(difference_convex) 
        hh_chosen_convex.append(hhs_run_details[ind_convex])
        print("Unscaled H: " +str(hh_chosen_convex[j])+"  R/aN : " +str(rrs_convex[ind_convex]))
#        print("Unscaled H: " +str(hh_chosen_concave[j])+"  R/aN : " +str(rrs_concave[ind_concave]))


    files_prop = glob.glob(files_properties[i])
    files_deta = glob.glob(files_details[i])



#    print(np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)) for i in files_deta]))
    hhs = np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[9]) for i in files_deta])
    kks = np.array([float(re.findall(r"[-+]?(?:\d*\.*\d+)",i)[10]) for i in files_deta])


#    #Indices of chosen hhs
   
    hh_chosen_convex_values=[]

    files_prop_chosen_convex=[]

    files_details_chosen_convex=[]

    for j in range(0,1):
        difference_convex=np.absolute(hhs-hh_chosen_convex[j])
        ind_convex=np.argmin(difference_convex) 
        hh_chosen_convex_values.append(hhs[ind_convex])
        files_prop_chosen_convex.append(files_prop[ind_convex])
        files_details_chosen_convex.append(files_deta[ind_convex])


#        print(files_prop_chosen_convex[j])
    
        hh_convex=hh_chosen_convex_values[j]

        data_prop_convex=np.loadtxt(files_prop_chosen_convex[j],skiprows=1)
        data_details_convex=np.loadtxt(files_details_chosen_convex[j],skiprows=1)


        sig_convex=data_details_convex[0]


        z_convex=data_prop_convex[:,2]


        eps_convex=data_prop_convex[:,8]


        aa_convex=np.power(sig_ref_convex/sig_convex,2.0/3.0)
        rr_convex=np.power(aa_convex,0.5)/(hh_convex)
        


        x_convex=z_convex*np.power(aa_convex,0.5)
        y_convex=eps_convex/sig_convex/np.power(aa_convex,0.5)


        x_zeros=x_convex[(y_convex==0)]
        y_zeros=y_convex[(y_convex==0)]
        
        x_first_step=x_convex[(y_convex>0) & (x_convex<0.1)]
        y_first_step=y_convex[(y_convex>0) & (x_convex<0.1)]

        x_first_step=np.append(x_first_step,x_zeros[0])
        y_first_step=np.append(y_first_step,y_zeros[0])

        x_second_step=x_convex[(y_convex>0) & (x_convex>0.1)]
        y_second_step=y_convex[(y_convex>0) & (x_convex>0.1)]

        x_second_step=np.append(x_second_step,x_zeros[-1])
        y_second_step=np.append(y_second_step,y_zeros[-1])

        ax_convex=ax12

        ax_convex.plot(x_first_step,y_first_step,linestyle='-',c=cl_orange,linewidth=2.0)
        ax_convex.plot(x_second_step,y_second_step,linestyle='-',c=cl_blue,linewidth=2.0)

        



ax12.set_xticks(np.arange(0,0.55,0.1))
ax12.set_yticks(np.arange(0,10,2))

ax12.set_xlim((0,np.max(x_convex)+0.005))
ax12.set_ylim(0,8)

#ax12.legend(frameon=False,loc='center',bbox_to_anchor=(.55,0.8))


######################
#### Printing plot ###
######################

plt.savefig("double_step_chend_centered.pdf")
