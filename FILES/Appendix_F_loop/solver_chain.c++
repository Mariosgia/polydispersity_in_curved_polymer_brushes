#include<iostream>
#include<stdlib.h>
#include<cmath>
#include<sstream>
#include<fstream>
#include<string>
#include<iomanip>
#include<vector>
#include <typeinfo>
#include <algorithm>


////////////////////////////////////////////////////////////////////
/// In this code we set the negative chain end density to zero /////
////////////////////////////////////////////////////////////////////

using namespace std;

const int ll=1000; // Number of point used to discretize
const double lim=0.000001; //Limit for convergence
int sol=1;//0 Melt 1 Good solvent
int mesh_type=1; //0 Uniform 1 Half-Cosine 2 Quarter-Cosine  (Use uniform for melt)
const int maxiter=50000; //Max iterations
const int mixing_type=2; //1=Simple mixing 2=lambdha mixing
const double lam00=0.005; // Mixing parameter for simple mixing
const double mix_mult_eez=1; // Mixing parameter multiplier to N's in EEZ 
double lammax=0.01; // Maximum mixing rate
const double lammin=0.0;// Minimum mixing rate


const int everyshow=100; //Show data every so
const int everyexport=100; //Update temp.dat 




const int qreadcumu=0; //0 Generate distribution from prob_choice 1 Read in cumulative distribution 
//Probability distribution details
const double dn=0.0001; //Difference between N's in probability distribution generated. Would recommend at least 10000 points used and more if distribution has really small values
int prob_choice=0; //0 Schulz-Zimm 1 Uniform from nmin_uni to nmax_uni 2 Uniform three step

//Schulz-Zimm parameters
double nmin_sch=0.0;
double nmax_sch=15.0;
double dw=1.02;
double kdw=1/(dw-1);
double prob_cutoff=5e-3;

//Uniform parameters
double nmin_uni=0.9;
double nmax_uni=1.1;


//Two step parameters
double a= 0.1 ; //proportion of chain in first step compared to second step
double n0= 0.29 ; //nmax for first step
double n1 = 0.91; //nmin for second step  
double n2 = 1.28; //nmax for second step
double small=0.00; // small number inbetween n0 and n1





//Constants used in program no need to change anything
const int ll1=ll+1;
const int ll2=ll-1;
const int vardim=2; 
double dif=10.0; //Difference in iterative solutions
int iter=0;
int prec1=6;
int prec2=2*prec1; //Precision of output
double sig,temp,res,res2,mtemp,step,ctemp,temp1,hh,kk,ff1,ff2,fftot,meandis,perc,zezz,factor,nmin;
double xs[ll1],phi[ll1],rhs[ll1],dx[ll1],yy1[ll1],yy2[ll1],dzdx[ll1],z[ll1],md[ll1],dis[ll1],pp[ll1],lambda[ll1],chenddz[ll1],yy[ll1];
double chend[ll1],eez[ll1]; //EEZ is multiplied with chend and it is either one or 0 depending on chend
int len,sgn,u1fin,u2fin,intervals,jj,mixtype,qmin;
double var[vardim][ll1],dvar[vardim][ll1];
double dchend[ll1],dlambda[ll1];
double alpha,nmax;
int qread, initsize, changelammax0;
bool eez_exist=false;

vector <double> nn ;
vector <long double> cumu;
vector <long double> prob;
vector <double> xinit ;
vector <double> yyinit ;

void generate_distribution(int prob_choice ,vector<double>& nn,vector<long double>& cumu,vector<long double>& prob);
void schulz_zimm(vector<double>& nn,vector<long double>& prob);
void uniform(vector<double>& nn,vector<long double>& prob);
void uniform_two_step(vector<double>& nn,vector<long double>& prob);


void generate_mesh(int mesh_type ,double (&dx)[ll1]);
void mixing(double (&var)[vardim][ll1],double (&dvar)[vardim][ll1], int mixing_type);



int main(int argn, char **argc ){


    if (argn==4) {

    hh=atof(argc[1]);
    kk=atof(argc[2]);
    qread=atof(argc[3]);

    } else {
    cout<<"incorrect number of parameters"<<endl ;
    cout<<"argc[1]=hh and argc[2]=kk and argc[3]=qread"<<endl ;
    exit(0);
    }


    /////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////  IMPORTATION START  /////////////////////////////////
    /////////////////////////////////////////////////////////////////////////////////





    if ( qreadcumu == 0) {
        
        
        generate_distribution(prob_choice,nn,cumu,prob);

    }

    else if (qreadcumu == 1) {

        ifstream stream;
        string x;
        string name="distribution_details.dat";
        stream.open(name);
        stream>>x;
        
        while (stream.eof() != true){

         nn.push_back(atof(x.c_str()));
         stream>>x;
         cumu.push_back(atof(x.c_str()));
         stream>>x;
        }

        stream.close();

      

        step=nn[1]-nn[0];
        len=nn.size();


    }


    nmax=*max_element(nn.begin(), nn.end());
    for (int i=0;i<len;i++){
        if (cumu[i] < 1e-30) {
            nmin=nn[i];
        }
    } 

    if ( nmin >1e-30) { qmin=1;}
    else { qmin=0;}
    cout<< " N min " << nmin << " N max " << nmax<<endl;

    stringstream rxit0;     
    rxit0 << "test_distribution.dat";
    ofstream writerxit0;
    writerxit0.open(rxit0.str().c_str());
    writerxit0 << std::setprecision(8);  
    for(int i=0;i<len-1;i++) {
    writerxit0 <<nn[i] << " "<<cumu[i]<< " "<< (cumu[i+1]-cumu[i])/step << endl;
    }
    writerxit0 <<nn[len-1] << " "<<cumu[len-1]<< " "<< (cumu[len-1]-cumu[len-2])/step << endl;
    writerxit0.close();

    ////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////  SETTING UP SIMULATION  ////////////////////////////
    ////////////////////////////////////////////////////////////////////////////////


    
    generate_mesh(mesh_type,dx);
    
//    for (int i=0;i<=ll;i++){ cout << xs[i] << " , " << dx[i] << endl;}

    if ( sol==1) {
    
       for (int i=0;i<=ll;i++){phi[i]=(1.0-xs[i]);}
    }
    else if (sol==0) {
        for (int i=0;i<=ll;i++){phi[i]=(1.0);}
    }
 

    if (qread == -1) {


        ifstream stream;
        string x;
        stream.open("cnf_yy.dat");
        stream>>x;

        while (stream.eof() != true){

        xinit.push_back(atof(x.c_str()));
        stream>>x;
        yyinit.push_back(atof(x.c_str()));
        stream>>x;
        }
        initsize=xinit.size();
        stream.close();

        yy[0]=0;
        for (int i=1;i<=ll;i++){
        for (int j=1;j<initsize;j++){
        if (xs[i]<=xinit[j+1]){
         mtemp=(yyinit[j+1]-yyinit[j])/(xinit[j+1]-xinit[j]);
         ctemp=yyinit[j]-mtemp*xinit[j];
         yy[i]=mtemp*xs[i]+ctemp;
         break;
         }
        }
        }
        yy[ll]=nmax;
        
    }
    
    else if ( qread == 1) {
        //Guestimating the form of N(U) using a flat curvature//
        if ( sol==0) {
        sig=(pow(2.0/3.0,0.5)/M_PI)*2.;
        for (int i=0;i<=ll;i++){rhs[i]=1.0-pow((1.0-xs[i]),0.5);}
        }
        else if (sol==1) {

            sig=4*(pow(2.0/3.0,0.5)/M_PI)/3.0;
            for (int i=0;i<=ll;i++){rhs[i]=1.0-pow((1.0-xs[i])/(1.0-xs[0]),1.5);}
        }
        rhs[ll]=1.0;

        //Calculation of yy
        yy[0]=0;
        jj=1;
        for (int i=1;i<=ll;i++){
        for (int j=jj;j<len;j++){
        if (rhs[i]<=cumu[j]){
         mtemp=(cumu[j]-cumu[j-1])/(step);
         ctemp=cumu[j]-mtemp*nn[j];
         yy[i]=(rhs[i]-ctemp)/mtemp;
         jj=j;
         break;
         }
        }
        }
        yy[ll]=nmax;


        //Calculation of zx
        for (int k=1;k<=ll;k++){
            z[k]=yy[k]*pow(xs[k],0.5)*2*pow(2.0/3.0,0.5)/M_PI;
            for (int j=1;j<=k-1;j++){z[k]=z[k]+pow(2.0/3.0,0.5)/M_PI*(0.5*(dx[j]+dx[j+1]))*(yy[j]-yy[k])/pow(xs[k]-xs[j],0.5);}
        }
        z[0]=0;


        //Calculation of m
        for (int k=0;k<=ll;k++) {lambda[k]=phi[k]*(1.0+2*hh*z[k]+kk*pow(z[k],2));}


    }


    
//////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////  START OF LOOP   ///////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////
   
    setprecision(prec2);

    for (int k=0;k<ll;k++) { eez[k]=1;}

    for (int k=0;k<ll;k++) {
        for (int i=0;i<2;i++) {
            dvar[i][k]=0;
            var[i][k]=yy[k];
        }
    }



    while (dif>lim) {
    

    iter+=1;

    
    //Calculation of zx
    for (int k=1;k<=ll;k++){
        z[k]=yy[k]*pow(xs[k],0.5)*2*pow(2.0/3.0,0.5)/M_PI;
        for (int j=1;j<=k-1;j++){z[k]=z[k]+pow(2.0/3.0,0.5)/M_PI*(0.5*(dx[j]+dx[j+1]))*(yy[j]-yy[k])/pow(xs[k]-xs[j],0.5);}
    }
    z[0]=0;


    //Calculation of m
    for (int k=0;k<=ll;k++) {lambda[k]=phi[k]*(1.0+2*hh*z[k]+kk*pow(z[k],2));}


    


    //Calculation of chend
    for (int k=0;k<ll;k++){
        if (k==0) { alpha=(lambda[1]-lambda[0])/dx[1]; }
        if (k>0) { alpha=(lambda[k+1]-lambda[k-1])/(2.0*(dx[k])); } 
        chend[k]=pow(2.0/3.0,0.5)/M_PI*(lambda[k]/pow(1.0-xs[k],0.5)-alpha*pow(1.0-xs[k],0.5));
        for (int j=k+1;j<ll;j++){chend[k]=chend[k]-pow(2.0/3.0,0.5)*(0.5*(dx[j]+dx[j+1]))/(2.0*M_PI)/pow((xs[j]-xs[k]),1.5)*(lambda[j]-lambda[k]-alpha*(xs[j]-xs[k]));}
    }

    //Enforcing constraint
    eez_exist=false;
    for (int k=0;k<=ll;k++) {  
        if (chend[k]<0) {
          dchend[k]=-chend[k];
          eez[k]=0;
          chend[k]=0;
          eez_exist=true;
        }
        else {
          dchend[k]=0;
          eez[k]=1;
        }
    }

    if ( sol== 0) {
        chend[ll]=2*chend[ll-1]-chend[ll-2]; //Not used in calculations just for plotting purposes as this goes to infinity
    }
    else if (sol ==1) {
        chend[ll]=0; // By definition
    }

    if (eez_exist) {
        ////Rescaling eps and m
        for (int k=0;k<ll;k++){        
            dlambda[k]=dchend[k]*pow(1.0-xs[k],0.5)*2*pow(3.0/2.0,0.5);
            for (int j=k+1;j<ll;j++){dlambda[k]=dlambda[k]+pow(3.0/2.0,0.5)*(0.5*(dx[j]+dx[j+1]))/pow(xs[j] - xs[k],0.5)*(dchend[j] - dchend[k]);}
            dlambda[k]=dlambda[k]+0.5*pow(3.0/2.0,0.5)*dx[ll]/pow(1.0 - xs[k],0.5)*(dchend[ll] - dchend[k]);
        }    
        factor=1.0/(lambda[0]+dlambda[0]);
        for (int k=0;k<=ll;k++){chend[k]=chend[k]*factor; lambda[k]=(lambda[k]+dlambda[k])*factor;} 

        //Finding EEZ
        for  (int k=0;k<ll;k++) {
            if (eez[k]==0) { u1fin=k; break;}
        }
        for  (int k=ll2;k>1;k--) {
            if (eez[k]==0) { u2fin=k; break;}
        }



        //////////////////////////////////////////////////////////////////////////////////////////////////////////////
        //////////////////////////////   Calculating quantities inside EEZ   /////////////////////////////////////////
        //////////////////////////////////////////////////////////////////////////////////////////////////////////////  



        //Calculation of m in EEZ - Somehow helps convergence in the EEZ-middle case for good solvent
        if (sol ==1 && qmin==0 ) {
           for (int k=1;k<ll;k++){
               if (eez[k]!=0) {continue;}
               lambda[k]=chend[k]*pow(1.0-xs[k],0.5)*2*pow(3.0/2.0,0.5);
               for (int j=k+1;j<ll;j++){lambda[k]=lambda[k]+pow(3.0/2.0,0.5)*(0.5*(dx[j]+dx[j+1]))*((chend[j] - chend[k])/pow(xs[j] - xs[k],0.5));}
               lambda[k]=lambda[k]+0.5*pow(3.0/2.0,0.5)/pow(1.0 - xs[k],0.5)*dx[ll]*(chend[ll] - chend[k]);
            }

            lambda[ll]=0;
            lambda[0]=1.0; 
       }

        //Calculation of z
        if (kk!=0){
            for (int k=1;k<ll;k++) {
                z[k]=(-hh+pow(hh*hh-kk*(1.0-lambda[k]/(phi[k])),0.5))/kk;
            }

        }
        if (kk==0){
            for (int k=1;k<ll;k++) {
                z[k]=(lambda[k]/(phi[k])-1.0)/(2*hh);
            }
        }
        
        //Calculation of yy in EEZ
        for (int k=1;k<=ll;k++) {
            if (eez[k]!=0) {continue;}
            alpha=(z[k]-z[k-1])/dx[k];
            yy2[k]=pow(3.0/2.0,0.5)*( (z[k]-z[0])/pow(xs[k],0.5)+alpha*pow(xs[k],0.5));
            for (int j=1;j<=k-1;j++) {yy2[k]=yy2[k]-pow(3.0/2.0,0.5)/2.0*(0.5*(dx[j]+dx[j+1]))/pow(xs[k]-xs[j],1.5)*(z[j]-z[k]-alpha*(xs[j]-xs[k])); }
        }
        yy2[0]=0;
        yy2[ll]=nmax;

    }


    //Sigma_c and sig calculation
    rhs[0]=0;
    temp=0.5*dx[1]*chend[0];
    for (int k=1;k<=ll;k++){
        temp=temp+0.5*dx[k]*(chend[k]+chend[k-1]);
        rhs[k] = temp;
    }

    if (sol==0) { //If melt chain end density goes to infinity at U=1
        sig=2.0/M_PI*pow(2.0/3.0,0.5)*(lambda[0]);
        for (int k=1;k<ll;k++){sig+=2.0/M_PI*pow(2.0/3.0,0.5)*0.5*(dx[k])*0.5*((lambda[k+1]-lambda[0])/pow(xs[k+1],0.5)+(lambda[k]-lambda[0])/pow(xs[k],0.5));}
        rhs[ll]=sig;
    }
    else if (sol==1) {
        sig=rhs[ll]; 
    }

    for (int k=0;k<=ll;k++){rhs[k]=rhs[k]/sig;}
    rhs[ll]=1.;

    //Calculation of yy1 outside EEZ
    for (int i=1;i<=ll;i++){
        if (eez[i]==0) continue;
        jj=1;
        for (int j=jj;j<=len;j++){
            if (rhs[i]<cumu[j]){               
                mtemp=(cumu[j]-cumu[j-1])/(step);
                ctemp=cumu[j]-mtemp*nn[j];
                yy1[i]=(rhs[i]-ctemp)/mtemp;
                jj=j;
                break;
            }
	    
        }
    }
    yy1[0]=0;
    yy1[ll]=nmax;





    for (int k=0;k<ll1;k++) {
    if (eez[k]==0) {continue;}
        dvar[0][k]=(yy1[k]-yy[k]);
            } 

    for (int k=0;k<ll1;k++) {
        if (eez[k]!=0) {continue;}
        dvar[0][k]=(yy2[k]-yy[k])*mix_mult_eez;
        } 
    
    //Mixing solutions via lamdha mixing
    yy[ll]=nmax;
    yy[0]=0;


    if (iter<=10) mixtype=1;
    if (iter>10) mixtype=mixing_type;
    mixing(var,dvar,mixtype);
    
    for (int k=0;k<ll1;k++) {
        yy[k]=var[0][k];
    }

    yy[ll]=nmax;
    yy[0]=0;




    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////// Exporting data ////////////////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    if (iter%everyexport==0){
        for (int k=1;k<ll;k++) {chenddz[k]=chend[k]/(z[k]-z[k-1])*dx[k];}
        chenddz[0]=2*chenddz[1]-chenddz[2];
        if (chenddz[0] <0 ) { chenddz[0]=0;}
        stringstream rxit1;     
        rxit1 << "temp.dat";
        ofstream writerxit1;
        writerxit1.open(rxit1.str().c_str());
        writerxit1 << std::setprecision(15);  
        writerxit1 <<"#1.U  2.N(U) 3.z 4.m 5.RHS 6. Chain end dz 7. Chend dU "<< endl;
        for(int k=0;k<ll1;k++) {
        writerxit1 <<xs[k]<<" "<<yy[k]<<" "<<z[k]<<" "<<lambda[k]<<" "<< rhs[k]<<" "<< chenddz[k]<<" " <<  chend[k] << endl;
        }
        writerxit1.close();
    }


    temp=0.0;
    for (int i=1;i<=ll;i++){
        if (eez[i] ==0) {
        temp+=(pow((yy[i]-yy2[i]),2));//Calculating convergence factor dif
        }
        else if (eez[i] ==1) {
        temp+=(pow((yy[i]-yy1[i]),2));//Calculating convergence factor dif
        }
    }
    dif=temp;

    temp=0;
    for (int i=0;i<=ll2;i++){temp+=(lambda[i+1]+lambda[i])*(z[i+1]-z[i])/2;}
    perc=(temp/(sig)-1)*100;
    if (perc<0) {perc=-perc;}

    //Calculating the free energy

    //Entropical part
    ff1=0;
    for(int i=0;i<=ll2;i++) {ff1+=(z[i+1]*lambda[i+1]+z[i]*lambda[i])*dx[i+1]/2.0;}
    ff1=0.5*ff1;

    //Excluded volume part 
    ff2=0;
    if ( sol ==1 ) {
        for(int i=0;i<=ll2;i++) {ff2+=((1.0-xs[i+1])*lambda[i+1]+(1.0-xs[i])*lambda[i])*(z[i+1]-z[i])/2.0;}
    }
    ff2=0.5*ff2;
    fftot=ff1+ff2;
    if (iter%everyshow==0) cout<<"Conv. "<< dif<< " iter "<< iter<< " H "<< hh<<" K "<< kk<<  " Perc. " << perc <<" sig "<< sig<<" Energy "<<fftot << " U1 "<< u1fin<<" U2 " << u2fin << endl ;

    if (iter==maxiter) {
     cout<<endl;
     cout<<"Max iterations reached"<<endl;
     cout<<endl;
     break;
    }


}



////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////END OF LOOP//////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////



    cout <<"Convergence factor: " << dif << endl;
    cout << "Number of iterations: " << iter << endl;



    //Calculation of zx
    for (int k=1;k<=ll;k++){
        z[k]=yy[k]*pow(xs[k],0.5)*2*pow(2.0/3.0,0.5)/M_PI;
        for (int j=1;j<=k-1;j++){z[k]=z[k]+pow(2.0/3.0,0.5)/M_PI*(0.5*(dx[j]+dx[j+1]))*(yy[j]-yy[k])/pow(xs[k]-xs[j],0.5);}
    }
    z[0]=0;


    //Calculation of average chain end distance
    meandis=0;
    for(int i=0;i<=ll2;i++) {meandis+=(chend[i+1]*z[i+1]+chend[i]*z[i])*dx[i+1]/2.0;}
    meandis=meandis/sig;

    for (int k=0;k<=ll2;k++){dzdx[k]=(z[k+1]-z[k])/dx[k+1];}
    dzdx[ll]=2*dzdx[ll-1]-dzdx[ll-2]; //Linear interpolation

    for (int k=1;k<=ll;k++){chenddz[k]=chend[k]/dzdx[k];}
    chenddz[0]=2*chenddz[1]-chenddz[2]; //Linear interpolation
    if  (chenddz[0]<0)  {chenddz[0]=0;}




    //Calculation of distance from the substrate
    if (hh<0) {
    for (int k=0;k<=ll;k++){dis[k]=-z[k];}
    }
    if (hh>0) {
    for (int k=0;k<=ll;k++){dis[k]=z[k];}
    }

    //Calculating monomers
    temp=0;
    for (int i=0;i<=ll2;i++){temp+=(lambda[i+1]+lambda[i])*(z[i+1]-z[i])/2;}

    cout<< "MONOMERS calculated: "<< temp<<endl;
    cout<< "Monomers expected: "<< sig<<endl;
    cout<< "Percentage Difference: " << (temp/(sig)-1)*100<<endl;


    //Calculating the free energy

    //Entropical part
    ff1=0;
    for(int i=0;i<=ll2;i++) {ff1+=(z[i+1]*lambda[i+1]+z[i]*lambda[i])*dx[i+1]/2.0;}
    ff1=0.5*ff1;

    //Excluded volume part //Need to change this as well
    ff2=0;
    if ( sol ==1 ) {
        for(int i=0;i<=ll2;i++) {ff2+=((1.0-xs[i+1])*lambda[i+1]+(1.0-xs[i])*lambda[i])*(z[i+1]-z[i])/2.0;}
    }
    ff2=0.5*ff2;
    fftot=ff1+ff2;

    
    if (u2fin>u1fin) zezz=z[u2fin]-z[u1fin];

    if (u2fin<=u1fin) zezz=0;
    

    ////////////////////
    /// OUTPUT FILES ///
    ////////////////////

//    ostringstream ss1,ss2,ss3,ss4;
//    ss1 <<fixed << setprecision(prec1)<<hh;
//    ss2 <<fixed<< setprecision(prec2)<<kk;
//    ss3 <<xs[u1fin];
//    ss4 <<xs[u2fin];

    string title="properties.dat";

    stringstream rxit;
    rxit << title;
    ofstream writerxit;
    writerxit.open(rxit.str().c_str());
    writerxit << std::setprecision(10);  
    writerxit <<"#1.U  2.dz/dU 3.z(U) 4.Distance 5.N(U) 6.m(U) 7.Phi(U) 8.Sigma_c 9.chend dz 10. dsigma/dU "<< endl;
    for(int k=0;k<ll1;k++) {
    writerxit <<xs[k]<<" "<<dzdx[k]<<" "<< z[k]<<" "<< dis[k]<<" "<< yy[k]<<" "<< lambda[k]<<" " <<phi[k]<<" " <<rhs[k]<<" " <<chenddz[k]<<" " <<chend[k]<<" " <<endl;
    }

    writerxit.close();

    string title2="details.dat";
    stringstream rxit2;
    rxit2 << title2;
    ofstream writerxit2;
    writerxit2.open(rxit2.str().c_str());
    writerxit2 << std::setprecision(10);  
    writerxit2 <<"# 1.Sigma 2.Height 3.EEZ height 4.F_1 5.F_2 6.F_tot 7.Mean Chain end distance "; 
    writerxit2 << "8.Percentage error 10.Conv. factor 13.U1 14.U2 15.z1 16.z2 17.H 18.K 19.Iter"<< endl;
    writerxit2 <<sig<<" "<<z[ll]<<" "<< zezz <<" "<< ff1<<" "<<ff2<<" "<< fftot <<" "<<meandis<<" "<<perc<<" ";
    writerxit2 <<dif<<" "<<xs[u1fin]<<" "<<xs[u2fin]<<" "<<z[u1fin]<<" "<<z[u2fin]<<" "<<hh<<" "<<kk<<" "<<iter<<endl;
    writerxit2.close();
    




    return 0;
    }

/////////////////
///END OF MAIN///
/////////////////

void generate_distribution(int prob_choice ,vector<double>& nn,vector<long double>& cumu,vector<long double>& prob) {

    long double summe,norm,nav;


    if ( prob_choice==0 ) {
        schulz_zimm(nn,prob);
    }
    
    else if ( prob_choice==1 ) {
        uniform(nn,prob);
    }

    else if ( prob_choice==2 ) {
        uniform_two_step(nn,prob);
    }



//    nav=0.5*prob[0]*nn[0]*step;
//    for (int i=1;i<len-1;i++) {nav+=prob[i]*nn[i]*step;}
//    nav+=0.5*prob[len-1]*nn[len-1]*step;




//    cout<< "Average N : " << nav << endl;

//    step=step/nav;
//    for (int i=0;i<=len;i++) {
//        prob[i]=prob[i]*nav;
//        nn[i]=nn[i]/nav;
//    }

//    nav=0.5*prob[0]*nn[0]*step;
//    for (int i=0;i<len;i++) {nav+=prob[i]*nn[i]*step;}
//    nav+=0.5*prob[len]*nn[len]*step;

//    cout<< "Average N : " << nav << endl;


    summe=0.0;
    cumu.push_back(summe);

    for (int i=1;i<len;i++){

        summe += 0.5*step*(prob[i-1]+prob[i]);
        cumu.push_back(summe);
    }

    norm = 1./summe;
    for (int i=0;i<len;i++){cumu[i]=cumu[i]*norm;}

//    stringstream rxit0;     
//    rxit0 << "test_distribution.dat";
//    ofstream writerxit0;
//    writerxit0.open(rxit0.str().c_str());
//    writerxit0 << std::setprecision(8);  
//    for(int i=0;i<=len;i++) {
//    writerxit0 <<nn[i] << " "<<cumu[i]<< endl;
//    }
//    writerxit0.close();

    
}

void schulz_zimm(vector<double>& nn,vector<long double>& prob) {

    long double x;
    long double y;
    double eps,norm;
    
    step=dn;
    len=static_cast<int>((nmax_sch-nmin_sch)/step+1);
    
    x=0.0;


    for (int i=0;i<len;i++){
        
        y=pow(kdw,kdw)*pow(x,kdw-1.0)/tgamma(kdw)*exp(-kdw*x);        
        if (y > prob_cutoff) { nn.push_back(x);  prob.push_back(y); }
	
        //nn.push_back(x);
       // prob.push_back(y);
        x+=step;        
    }
   len=nn.size();
   // norm=0.5*prob[0]*step;    
   // for (int i=1;i<len-1;i++) {norm+=prob[i]*step;}
   // norm+=0.5*prob[len-1]*step;
   //eps=1.0-norm;

    //for (int i=0;i<len;i++) {prob[i]=prob[i]+eps/(nmax_sch-nmin_sch);}

    norm=0.5*prob[0]*step;    
    for (int i=1;i<len;i++) {norm+=prob[i]*step;}
    norm+=prob[len]*step;

    cout<< "Schulz zimm norm is " << norm<<endl;
    


}

void uniform(vector<double>& nn,vector<long double>& prob) {

    double x;
    double y;
    double norm;
    
    step=dn;
    len=static_cast<int>((nmax_uni-nmin_uni)/step+1);
    x=nmin_uni;

    for (int i=0;i<len;i++){
        
        y=1.0/(nmax_uni-nmin_uni);        
        nn.push_back(x);
        prob.push_back(y);
        x+=step;        
    }

    norm=0.5*prob[0]*step;    
    for (int i=1;i<len-1;i++) {norm+=prob[i]*step;}
    norm+=0.5*prob[len-1]*step;

    for (int i=0;i<len;i++) {prob[i]=prob[i]/norm;}


}

void uniform_two_step(vector<double>& nn,vector<long double>& prob) {

    double x;
    double y;
    double eps,h0,h1,r,norm,nav;
    
    step=dn;
    if (small >0.0 ) {len=static_cast<int>((n2)/step+1);}
    else {len=static_cast<int>((n2-n1)/step+1+(n0)/step+1);}
    x=0.0;

    r=(n2-n1)*a/(n0-n0*a);
    h1=(2.0-small*(pow(n1,2)-pow(n0,2)))/(pow(n0,2)*r+pow(n2,2)-pow(n1,2));
    h0=h1*r;
    
    nn.push_back(x);
    prob.push_back(h0);
    if ( small>0.0) {
        for (int i=1;i<len;i++){
            
            x+=step;  
            if ( x <= n0 || abs(x-n0) < 0.0000001) {y=h0;}
//            else if ( x==n0) {y=(small+h0)/2.0;}
            else if ( x < n1 && x > n0) {y=small;}
//            else if ( x==n1) {y=(small+h1)/2.0;}
            else if ( x >= n1 || abs(x-n1) < 0.0000001) {y=h1;}
            nn.push_back(x);
            prob.push_back(y);
                  
        }
    }

    else {
        for (int i=1;i<len;i++){

            x+=step;  
            if ( x < n0) {y=h0;} 
            else if ( x >= n1) {y=h1;}
            nn.push_back(x);
            prob.push_back(y);

            if ( abs(x-n0) < 0.0000001 ) {x=n1-step;}
        
        }
    }
        
    
    norm=0.5*prob[0]*step;    
    for (int i=1;i<len-1;i++) {norm+=prob[i]*step;}
    norm+=0.5*prob[len-1]*step;

    for (int i=0;i<len;i++) {prob[i]=prob[i]/norm;}
    
}


void generate_mesh(int mesh_type ,double (&dx)[ll1]){
    
    if (mesh_type ==0) {

        for (int k=0;k<=ll;k++) {dx[k]=1.0/ll;}
    }

    else if (mesh_type ==1) {
        for (int k=1;k<=ll;k++) {dx[k]=0.5*(cos(M_PI*(k-1)/ll) - cos(M_PI*k/ll));}
    }

    else if (mesh_type ==2) {
        for (int k=1;k<=ll;k++) {dx[k]=(cos(M_PI*(k-1)/(2.0*ll)) - cos(M_PI *(k)/(2.0*ll)));}
    }

    

    xs[0]=0.0;
    dx[0]=0.0;
    for (int k=1;k<=ll;k++){xs[k]=xs[k-1]+dx[k];}
    

    stringstream rxit;     
    rxit << "test_dx.dat";
    ofstream writerxit;
    writerxit.open(rxit.str().c_str());
    writerxit << std::setprecision(8);  
    for(int k=0;k<=ll;k++) {
    writerxit <<k << " "<<dx[k]<< " " <<xs[k]<< endl;
    }
    writerxit.close();
}

void mixing(double (&var)[vardim][ll1],double (&dvar)[vardim][ll1],int mixtype) {
    
    double lam0,sum1,sum2;

    if ( mixtype == 1) {

        lam0 = lam00;

    }
    else if ( mixtype == 2) {
        sum1=0.0;
        for (int k=0;k<=ll;k++) {sum1 = sum1 + pow((var[1][k]-var[0][k]),2);}
        sum2=0.0;
        for (int k=0;k<=ll;k++) {sum2 = sum2 + pow((dvar[1][k]-dvar[0][k]),2);}

        lam0=pow(sum1/sum2,0.5);
        if (lam0 <lammin|| isnan(lam0)) { lam0=lammin;}
        if (lam0 >lammax) { lam0=lammax;}
    }

    for (int k=0;k<ll;k++) { 
        var[1][k]=var[0][k];
        dvar[1][k]=dvar[0][k];
        var[0][k]=var[0][k]+lam0*dvar[0][k];
    }

}


