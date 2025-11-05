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


///////////////////////////////////////////////////////////////////////////
//// In this code start we aim to find the chain length distribution  /////
//// given the chain the desired chain end density and the "geometry" /////
////        Only tested for uniform space grids and good solvent.     /////
///////////////////////////////////////////////////////////////////////////

using namespace std;

const int ll=1000;
const double lim=1e-10;
int sol=1;
int mesh_type=0; // 0= uniform 1=cosine
const int maxiter=10000; //Max iterations
const int mixing_type=2; //1=Simple mixing 2=lambdha mixing
const double lam00=0.005; // Mixing parameter for simple mixing
double lammax=0.01;
const double lammin=0.0;
const int pts_dif=4; //Central difference points 

const int everyshow=100; //Show data every so
const int everyexport=100; //Update temp.dat 




const int qreadcumu=0; //0 Generate distribution from prob_choice 1 Read in cumulative distribution 
//Probability distribution details
const double dz=0.0001; //Difference between z's in epsilon(z).



int prob_choice=0; // 0 = parabola 1=gap-parabola 2=double-gap parabola

//Parabola parameters
double zmax_para=1.0; 

//Gap-Parabola parameters
double zmax_gap_para=1.0; 
double gap=0.2; 

//Double-Gap-Parabola parameters
double zmax_double_gap_para=1.0; 
double gap1=0.0; 
double gap2=0.3; 
double gap3=0.5;

//Constants used in program no need to change anything
const int ll1=ll+1;
const int ll2=ll-1;
const int vardim=2; 
double dif=10.0; //Difference in iterative solutions
int iter=0;
int prec1=6;
int prec2=2*prec1; //Precision of output
double sig,sig1,temp,mtemp,step,ctemp,temp1,hh,kk,ff1,ff2,fftot,meandis,perc,zezz,factor,error_perc;
double xs[ll1],phi[ll1],rhs[ll1],dx[ll1],z[ll1],z1[ll1],z2[ll1],dzdx[ll1],dis[ll1],pp[ll1],lambda[ll1],chenddz[ll1],yy[ll1],prob[ll1],tt[ll1],probtt[ll1];
double chend[ll1];
int len,len_temp,jj,mixtype;
double var[vardim][ll1],dvar[vardim][ll1];
double alpha,zmax,zmin,qq,nav,mlin,clin,norm;
int qread, initsize;


vector <double> zztemp ;
vector <double> chenddz_temp;

vector <double> zzs ;
vector <double> chenddz_real;

vector <double> xinit ;
vector <double> zzinit;

void generate_distribution(int prob_choice ,vector<double>& zzs,vector<double>& chenddz_real); //Has to be normalized
void parabola(vector<double>& zzs,vector<double>& chenddz_real);
void gap_parabola(vector<double>& zzs,vector<double>& chenddz_real);
void double_gap_parabola(vector<double>& zzs,vector<double>& chenddz_real);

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
        
        
        generate_distribution(prob_choice,zzs,chenddz_real);

    }

    else if (qreadcumu == 1) {

        ifstream stream;
        string x;
        string name="distribution_details.dat";
        stream.open(name);
        stream>>x;
        

        while (stream.eof() != true){

         zztemp.push_back(atof(x.c_str()));
         stream>>x;
         chenddz_temp.push_back(atof(x.c_str()));
         stream>>x;
        }

        stream.close();


        len_temp=zztemp.size();

        zmax=*max_element(zztemp.begin(), zztemp.end());
        step=dz;
        len=static_cast<int>((zmax)/step);

        for (int i=0;i<=len;i++){zzs.push_back(i*step);}


        chenddz_real.push_back(chenddz_temp[0]);
        jj=0;
        for (int i=1;i<len;i++){
        for (int j=jj;j<len_temp;j++){
        if (zzs[i]<=zztemp[j+1]){
         mtemp=(chenddz_temp[j+1]-chenddz_temp[j])/(zztemp[j+1]-zztemp[j]);
         ctemp=chenddz_temp[j]-mtemp*zztemp[j];
         chenddz_real.push_back(mtemp*zzs[i]+ctemp);
         jj=j-1;
         break;
         }
        }
        }
        chenddz_real.push_back(chenddz_temp[len_temp-1]);
    
        temp=0;
        for (int k=0;k<=len;k++){temp+=(chenddz_real[k+1]+chenddz_real[k])*(zzs[k+1]-zzs[k])/2;}
    
        for (int k=0;k<=len;k++){
            chenddz_real[k]=chenddz_real[k]/temp;
        }

    }


    zmax=*max_element(zzs.begin(), zzs.end());





    stringstream rxit0;     
    rxit0 << "test_distribution.dat";
    ofstream writerxit0;
    writerxit0.open(rxit0.str().c_str());
    writerxit0 << std::setprecision(8);  
    for(int i=0;i<=len;i++) {
    writerxit0 <<zzs[i] << " "<<chenddz_real[i]<< endl;
    }
    writerxit0.close();



    ////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////  SETTING UP SIMULATION  ////////////////////////////
    ////////////////////////////////////////////////////////////////////////////////


    
    generate_mesh(mesh_type,dx);
    

    if ( sol==1) {
    
       for (int i=0;i<=ll;i++){phi[i]=(1.0-xs[i]);}
    }
    else if (sol==0) {
        for (int i=0;i<=ll;i++){phi[i]=(1.0);}
    }
 

    if (qread == -1) {


        ifstream stream;
        string x;
        stream.open("cnf_zz.dat");
        stream>>x;

        while (stream.eof() != true){

        xinit.push_back(atof(x.c_str()));
        stream>>x;
        zzinit.push_back(atof(x.c_str()));
        stream>>x;
        }
        initsize=xinit.size();
        stream.close();

        z[0]=0;
        for (int i=1;i<=ll;i++){
        for (int j=1;j<initsize;j++){
        if (xs[i]<=xinit[j+1]){
         mtemp=(zzinit[j+1]-zzinit[j])/(zzinit[j+1]-zzinit[j]);
         ctemp=zzinit[j]-mtemp*zzinit[j];
         z[i]=mtemp*xs[i]+ctemp;
         break;
         }
        }
        }
        z[ll]=zmax;
        
    }
    
    else if ( qread == 1) {
        //Using a straight line estimate for z(U)
        for (int k=1;k<=ll;k++){
            z[k]=zmax*xs[k];
        }
        z[0]=0;


    }




    setprecision(prec2);


    for (int k=0;k<ll;k++) {
        for (int i=0;i<2;i++) {
            dvar[i][k]=0;
            var[i][k]=z[k];
        }
    }



////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////  START OF LOOP   ///////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////
   

    while (dif>lim) {
    

    iter+=1;

    

    for (int k=0;k<=ll2;k++){dzdx[k]=(z[k+1]-z[k])/dx[k+1];}
    dzdx[ll]=2*dzdx[ll-1]-dzdx[ll-2]; //Linear interpolation

    

    chenddz[0]=chenddz_real[0]; 
    jj=0;
    for (int i=1;i<=ll;i++){
    for (int j=jj;j<len;j++){
    if (z[i]<=zzs[j+1]){
     mtemp=(chenddz_real[j+1]-chenddz_real[j])/(step);
     ctemp=chenddz_real[j]-mtemp*zzs[j];
     chenddz[i]=mtemp*zzs[j]+ctemp;
     jj=j-1;
     break;
     }
    }
    }
    chenddz[ll]=chenddz_real[len-1];
    

    //Calculation of chend
    for (int k=0;k<=ll;k++) {chend[k]=chenddz[k]*dzdx[k];} 


    //Calculation of pp
    for (int k=0;k<ll;k++){
           pp[k]=chend[k]*pow(1.0-xs[k],0.5)*2*pow(3.0/2.0,0.5);
           for (int j=k+1;j<ll;j++){pp[k]=pp[k]+pow(3.0/2.0,0.5)*(0.5*(dx[j]+dx[j+1]))*((chend[j] - chend[k])/pow(xs[j] - xs[k],0.5));}
           pp[k]=pp[k]+0.5*pow(3.0/2.0,0.5)/pow(1.0 - xs[k],0.5)*dx[ll]*(chend[ll] - chend[k]);
        }


    qq=pp[0];
    sig1=1/qq;
    //Calculation of lambda
    for (int k=0;k<=ll;k++){lambda[k]=pp[k]/qq;}

    lambda[ll]=phi[ll]*(1.0+2*hh*zmax+kk*pow(zmax,2));
    lambda[0]=1.0;

    

    //Calculation of new z
    if (kk!=0){
        for (int k=1;k<ll;k++) {
            z1[k]=(-hh+pow(hh*hh-kk*(1.0-lambda[k]/(phi[k])),0.5))/kk;
        }

    }
    if (kk==0){
        for (int k=1;k<ll;k++) {
            z1[k]=(lambda[k]/(phi[k])-1.0)/(2*hh);
        }
    }
    
    z1[0]=0;
    z1[ll]=zmax;



    ////////////////////////////
    ///// EXTRA CALCULATIONS ///
    ////////////////////////////
    //Calculation of yy in EEZ

    for (int k=1;k<=ll;k++) {
        alpha=(z[k]-z[k-1])/dx[k];
        tt[k]=pow(3.0/2.0,0.5)*( (z[k]-z[0])/pow(xs[k],0.5)+alpha*pow(xs[k],0.5));
        for (int j=1;j<=k-1;j++) {tt[k]=tt[k]-pow(3.0/2.0,0.5)/2.0*(0.5*(dx[j]+dx[j+1]))/pow(xs[k]-xs[j],1.5)*(z[j]-z[k]-alpha*(xs[j]-xs[k])); }
        }
    tt[0]=0;
    
    //Sigma_c calculation
    rhs[0]=0;
    temp=0.5*dx[1]*chend[0];
    for (int k=1;k<=ll;k++){
        temp=temp+0.5*dx[k]*(chend[k]+chend[k-1]);
        rhs[k] = temp;
    }



    for (int k=pts_dif;k<=ll-pts_dif-20;k++){
        probtt[k]=(rhs[k+pts_dif]-rhs[k-pts_dif])/((tt[k+pts_dif]-tt[k-pts_dif]));
    }
    
    for (int k=ll-pts_dif-19;k<=ll-1;k++){
        probtt[k]=(rhs[k+1]-rhs[k-1])/((tt[k+1]-tt[k-1]));
    }
    probtt[ll]=(rhs[ll]-rhs[ll-1])/((tt[ll]-tt[ll-1]));

//    for (int k=ll-pts_dif-1;k<=ll;k++){
//        probtt[k]=(rhs[k]-rhs[k-1])/((tt[k]-tt[k-1]));
//    }

    for (int k=pts_dif-1;k>=0;k--){
        probtt[k]=(rhs[k+1]-rhs[k])/((tt[k+1]-tt[k]));
    }


//    for (int k=ll-pts_dif-1;k<=ll;k++){
//        mlin=(probtt[k-1]-probtt[k-2])/(tt[k-1]-tt[k-2]);
//        clin=probtt[k-2]-mlin*tt[k-2];
//        probtt[k]=mlin*tt[k]+clin;
//    }

//    for (int k=pts_dif-1;k>=0;k--){
//        mlin=(probtt[k+2]-probtt[k+1])/(tt[k+2]-tt[k+1]);
//        clin=probtt[k+1]-mlin*tt[k+1];
//        probtt[k]=mlin*tt[k]+clin;
//    }



    for (int k=0;k<=ll;k++){
        if (probtt[k]<0) probtt[k]=0;
    }

   

    sig=0.0;
    for (int k=0;k<ll;k++){sig+=(probtt[k+1]*tt[k+1]+probtt[k]*tt[k])*(tt[k+1]-tt[k])/2;} //sig tilde ^-1/3
    sig=1/pow(sig,3); //sig tilde

    temp1=pow(sig,-1.0/3.0);
    for (int k=0;k<=ll;k++){ 
        yy[k]=tt[k]/temp1;
        prob[k]=probtt[k]*temp1;
     }

    
    norm=0.0;
    for (int k=0;k<ll;k++){norm+=(prob[k+1]+prob[k])*(yy[k+1]-yy[k])/2;}


    nav=0.0;
    for (int k=0;k<ll;k++){nav+=(prob[k+1]*yy[k+1]+prob[k]*yy[k])*(yy[k+1]-yy[k])/2;}


    //Calculation of z2
    for (int k=1;k<=ll;k++){
        z2[k]=temp1*yy[k]*pow(xs[k],0.5)*2*pow(2.0/3.0,0.5)/M_PI;
        for (int j=1;j<=k-1;j++){z2[k]=z2[k]+temp1*pow(2.0/3.0,0.5)/M_PI*(0.5*(dx[j]+dx[j+1]))*(yy[j]-yy[k])/pow(xs[k]-xs[j],0.5);}
    }
    z2[0]=0;

    ////////////////////////////////
    ///// END EXTRA CALCULATIONS ///
    ////////////////////////////////




    for (int k=0;k<ll1;k++) { dvar[0][k]=(z1[k]-z[k]);} 


    
    //Mixing solutions via lamdha mixing
    if (iter<=10) mixtype=1;
    if (iter>10) mixtype=mixing_type;
    mixing(var,dvar,mixtype);
    
    for (int k=0;k<ll1;k++) {
        z[k]=var[0][k];
    }

    z[ll]=zmax;
    z[0]=0;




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
        writerxit1 <<"#1.U  2.N(U) 3.z 4.m 5.RHS 6. Chain end dz 7. Chend dU 8.dzdx 9.Prob. dis 10.z2"<< endl;
        for(int k=0;k<ll1;k++) {
        writerxit1 <<xs[k]<<" "<<yy[k]<<" "<<z[k]<<" "<<lambda[k]<<" "<< rhs[k]<<" "<< chenddz[k]<<" " <<  chend[k]<<" " <<  dzdx[k] << " " << prob[k]<< " " << z2[k] <<endl;
        }
        writerxit1.close();
    }


    temp=0.0;
    for (int i=1;i<ll;i++){
        temp+=(pow((z[i]-z1[i]),2))*(dx[i]+dx[i+1]);  //Calculating convergence factor dif
    }
    temp+=(pow((z[ll]-z1[ll]),2))*dx[ll];
    dif=temp*0.5;

    perc=(rhs[ll]-1)*100;
    if (perc<0) {perc=-perc;}

    //Calculating the free energy

    //Entropical part
    ff1=0;
    temp1=pow(sig,1.0/3.0);
    for(int i=0;i<=ll2;i++) {ff1+=temp1*(z[i+1]*lambda[i+1]+z[i]*lambda[i])*dx[i+1]/2.0;}
    ff1=0.5*ff1;

    //Excluded volume part 
    ff2=0;
    if ( sol ==1 ) {
        for(int i=0;i<=ll2;i++) {ff2+=temp1*((1.0-xs[i+1])*lambda[i+1]+(1.0-xs[i])*lambda[i])*(z[i+1]-z[i])/2.0;}
    }
    ff2=0.5*ff2;
    fftot=ff1+ff2;
    if (iter%everyshow==0) cout<<"Conv. "<< dif<< " iter "<< iter<< " H "<< hh<<" K "<< kk<<  " Perc. " << perc <<" hh "<< hh<<" kk "<< kk;
    if (iter%everyshow==0) cout <<" Energy "<<fftot << " nav " << nav << " norm " << norm<<" sig " << sig<< " sig1 " << sig1<<   endl;
    if (iter==maxiter) {
     cout<<endl;
     cout<<"Max iterations reached"<<endl;
     cout<<endl;
     break;
    }

}



//////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////END OF LOOP//////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////



    cout <<"Convergence factor: " << dif << endl;
    cout << "Number of iterations: " << iter << endl;

//    

    //Calculation of average chain end distance
    meandis=0;
    for(int i=0;i<=ll2;i++) {meandis+=(chend[i+1]*z[i+1]+chend[i]*z[i])*dx[i+1]/2.0;}
    meandis=meandis*pow(sig,1.0/3.0);


    //Calculation of distance from the substrate
    if (hh<0) {
    for (int k=0;k<=ll;k++){dis[k]=-z[k];}
    }
    if (hh>0) {
    for (int k=0;k<=ll;k++){dis[k]=z[k];}
    }



//    //Calculating the free energy

    //Entropical part
    ff1=0;
    temp1=pow(sig,1.0/3.0);
    for(int i=0;i<=ll2;i++) {ff1+=temp1*(z[i+1]*lambda[i+1]+z[i]*lambda[i])*dx[i+1]/2.0;}
    ff1=0.5*ff1;

    //Excluded volume part 
    ff2=0;
    if ( sol ==1 ) {
        for(int i=0;i<=ll2;i++) {ff2+=temp1*((1.0-xs[i+1])*lambda[i+1]+(1.0-xs[i])*lambda[i])*(z[i+1]-z[i])/2.0;}
    }
    ff2=0.5*ff2;
    fftot=ff1+ff2;



    error_perc=0.0;
    for(int i=0;i<ll;i++) { 
	    if (yy[i]>yy[i+1]) { error_perc+=1;}
    }
    error_perc=error_perc*100.0/ll;


//    ////////////////////
//    /// OUTPUT FILES ///
//    ////////////////////



    string title="properties.dat";

    stringstream rxit;
    rxit << title;
    ofstream writerxit;
    writerxit.open(rxit.str().c_str());

    writerxit <<"#1.U  2.dz/dU 3.z(U) 4.Distance 5.N(U) 6.m(U) 7.Phi(U) 8.Sigma_c 9.chend dz 10. chend dU 11.P(N) "<< endl;
    for(int k=0;k<ll1;k++) {
    writerxit <<xs[k]<<" "<<dzdx[k]<<" "<< z[k]<<" "<< dis[k]<<" "<< yy[k]<<" "<< lambda[k]<<" " <<phi[k]<<" " <<rhs[k]<<" " <<chenddz[k]<<" " <<chend[k]<<" " << prob[k] <<endl;
    }

    writerxit.close();

    string title2="details.dat";
    stringstream rxit2;
    rxit2 << title2;
    ofstream writerxit2;
    writerxit2.open(rxit2.str().c_str());

    writerxit2 <<"# 1.Sigma 2.Height 3.F_1 4.F_2 5.F_tot 6.Mean Chain end distance "; 
    writerxit2 << "7.Percentage error 8.Conv. factor 9.H 10.K 11.Iter 12.Error_perc"<< endl;
    writerxit2 <<sig<<" "<<z[ll] <<" "<< ff1<<" "<<ff2<<" "<< fftot <<" "<<meandis<<" "<<perc<<" ";
    writerxit2 <<dif<<" "<<hh<<" "<<kk<<" "<<iter<<" "<<error_perc<<endl;
    writerxit2.close();
//    




    return 0;
    }

/////////////////
///END OF MAIN///
/////////////////

void generate_distribution(int prob_choice ,vector<double>& zzs,vector<double>& chenddz_real) {

    long double summe,norm,nav;


    if ( prob_choice==0 ) {
        parabola(zzs,chenddz_real);
    }
     
    else if ( prob_choice==1 ) {
        gap_parabola(zzs,chenddz_real);
    }

    else if ( prob_choice==2 ) {
        double_gap_parabola(zzs,chenddz_real);
    }

    
}

void parabola(vector<double>& zzs,vector<double>& chenddz_real) {

    long double x;
    long double y;
    double eps,norm,summe;
    
    step=dz;
    len=static_cast<int>((zmax_para)/step);
    
    x=-step;


    for (int i=0;i<=len;i++){
        x+=step;        
        y=x*(zmax_para-x);        
        zzs.push_back(x);
        chenddz_real.push_back(y); 

    }
    
    chenddz_real[len]=0.0;
    summe=0.0;
    for (int i=1;i<=len;i++){
        summe += 0.5*step*(chenddz_real[i-1]+chenddz_real[i]);
    }

    norm=1.0/summe;
    for (int i=0;i<=len;i++){chenddz_real[i]=chenddz_real[i]*norm;}
    chenddz_real[len]=0.0;

    
}

void gap_parabola(vector<double>& zzs,vector<double>& chenddz_real) {

    long double x;
    long double y;
    double eps,norm,summe;
    
    step=dz;
    len=static_cast<int>((zmax_gap_para)/step);
    
    x=-step;


    for (int i=0;i<=len;i++){
        x+=step;   
        if (x<gap) { y=0.0;}     
        else {y=(x-gap)*(zmax_gap_para-x);}        
        zzs.push_back(x);
        chenddz_real.push_back(y); 

    }
    
    chenddz_real[len]=0.0;
    summe=0.0;
    for (int i=1;i<=len;i++){
        summe += 0.5*step*(chenddz_real[i-1]+chenddz_real[i]);
    }

    norm=1.0/summe;
    for (int i=0;i<=len;i++){chenddz_real[i]=chenddz_real[i]*norm;}
    chenddz_real[len]=0.0;

    
}

void double_gap_parabola(vector<double>& zzs,vector<double>& chenddz_real) {

    long double x;
    long double y;
    double eps,norm,summe;
    
    step=dz;
    len=static_cast<int>((zmax_double_gap_para)/step);
    
    x=-step;


    for (int i=0;i<=len;i++){
        x+=step;   
        if (x<gap1) { y=0.0;}     
        else if (x>=gap1 and x<=gap2) {y=(x-gap1)*(gap2-x);}
        else if (x>gap2 and x<gap3) {y=0;}      
        else if (x>=gap3 and x<=zmax_double_gap_para) {y=(x-gap3)*(zmax_double_gap_para-x);}      
        zzs.push_back(x);
        chenddz_real.push_back(y); 
    }
    
    chenddz_real[len]=0.0;
    summe=0.0;
    for (int i=1;i<=len;i++){
        summe += 0.5*step*(chenddz_real[i-1]+chenddz_real[i]);
    }

    norm=1.0/summe;
    for (int i=0;i<=len;i++){chenddz_real[i]=chenddz_real[i]*norm;}
    chenddz_real[len]=0.0;

    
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

