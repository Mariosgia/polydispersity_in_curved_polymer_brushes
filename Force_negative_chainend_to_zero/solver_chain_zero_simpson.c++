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
///             and use the Simpson rule to integrate.         /////
////////////////////////////////////////////////////////////////////

using namespace std;

const int ll=5000;
const int ll1=ll+1;
const int ll2=ll-1;

const double lim = 0.00000001; //Limit for convergence

const double r=0.05; //Mixing parameter for outside EEZ
const double r1=1-r;//
//const double r=0.001; //Mixing parameter for inside EEZ
//const double r1=1-r;//
const int maxiter=5000; //Max iterations


const double qq = -pow(2.0/3.0,0.5)/M_PI;
double dif=10.0; //Difference in iterative solutios
int iter=0;

int prec1=6;
int prec2=2*prec1;



double sig,temp,res,res2,mtemp,step,ctemp,temp1,hh,kk,ff1,ff2,fftot,meandis,dxx,perc,zezz,dif2;
double xs[ll1],rhs[ll1],dydx1[ll1],yy1[ll1],yy2[ll1],dzdx[ll1],z[ll1],md[ll1],ii[ll1],dis[ll1],pp[ll1],m[ll1],chenddz[ll1],rhs2[ll1],chend2[ll1],yy3[ll1],yy[ll1],dummy[ll1];
double chend[ll1],ind[ll1];
int len,sgn,u1fin,u2fin,intervals;

double simpson(int p,int s,double dum[]); //Integrate using simpson's 1/3 rule to integrate dum from p to s used internally throught integrate function
double integrate(int p,int s,double dum[]);

int main(int argn, char **argc ){


    if (argn==3) {

    hh=atof(argc[1]);
    kk=atof(argc[2]);

    } else {
    cout<<"incorrect number of parameters"<<endl ;
    cout<<"argc[1]=hh and argc[2]=kk"<<endl ;
    exit(0);
    }


    /////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////  IMPORTATION START  /////////////////////////////////
    /////////////////////////////////////////////////////////////////////////////////

    vector <double> nn ;
    vector <long double> cumu;

    ifstream stream;
    string x;


    string name="cumulative.dat";

    stream.open(name);

    stream>>x;

    while (stream.eof() != true){

     nn.push_back(atof(x.c_str()));
     stream>>x;
     cumu.push_back(atof(x.c_str()));
     stream>>x;
    }

    stream.close();


    vector <long double> prob;

    ifstream stream1;

    string name1="prob_dis.dat";

    stream.open(name1);

    stream1>>x;


    while (stream.eof() != true){

     stream>>x;
     stream>>x;
     prob.push_back(atof(x.c_str()));

    }

    stream.close();

    ifstream stream2;
    string name2="details.dat";

    stream.open(name2);

    stream2>>x;

    temp=0;
    double nmax;
    while (stream.eof() != true){
    stream>>x;
    temp+=1;
    if(temp==1) nmax=atof(x.c_str());
    }
    temp=0;
    stream.close();



    ////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////  IMPORTATION DONE  /////////////////////////////////
    ////////////////////////////////////////////////////////////////////////////////


    dxx=1.0/ll;
    for (int i=1;i<ll1;i++){xs[i]=xs[i-1]+dxx;}


    step=nn[1]-nn[0];
    len=nn.size();

    //Guestimating the form of N(U) using a flat curvature//
    sig=-4*qq/3.0*pow(1,1.5);

    for (int i=0;i<=ll;i++){rhs[i]=1.0-pow((1.0-xs[i])/(1.0-xs[0]),1.5);}
    rhs[ll]=1.0;

    //Calculation of yy



    yy[0]=0;
    for (int i=1;i<=ll;i++){
    for (int j=1;j<len;j++){
    if (rhs[i]<=cumu[j]){
     mtemp=(cumu[j]-cumu[j-1])/(step);
     ctemp=cumu[j]-mtemp*nn[j];
     yy[i]=(rhs[i]-ctemp)/mtemp;
     break;
     }
    }
    }
    yy[ll]=nmax;

    //Calculation of dydx1
    for (int i=0;i<ll;i++){dydx1[i]=(yy[i+1]-yy[i])/dxx;}
    dydx1[ll]=2*dydx1[ll-1]-dydx1[ll-2];//Linear interpolation



    //Calculation of zx
     for (int k=1;k<=ll;k++){
      temp=0;
      temp=(yy[0]-yy[k])/pow(xs[k]-xs[0],0.5)/2.0;
      for (int i=1;i<=k-1;i++)  {temp+=((yy[i]-yy[k])/pow(xs[k]-xs[i],0.5));} //i=k term is zero
      temp=temp*dxx;
      z[k]=-qq*(temp+2*yy[k]*pow(xs[k],0.5));
    }
    z[0]=0;

    //Calculation of m
    for (int k=0;k<=ll;k++) {m[k]=(1.0-xs[k])*(1.0+2*hh*z[k]+kk*pow(z[k],2));}

    for (int k=0;k<ll;k++){md[k]=(m[k+1]-m[k])/dxx;}
    md[ll]=2*md[ll-1]-md[ll-2];//Linear interpolation


//    stringstream rxit1;
//    rxit1 << "temp.dat";
//    ofstream writerxit1;
//    writerxit1.open(rxit1.str().c_str());
//    writerxit1 <<"#1.U  2.dN/du(U) 3.N1(U) 4.zx 5.m 6. Chain end 7.md 8.dzdu 9. RHS "<< endl;
//    for(int k=0;k<ll1;k++) {
//    writerxit1 <<xs[k]<<" "<< dydx1[k]<<" "<<yy[k]<<" "<<z[k]<<" "<<m[k]<<" "<< chend[k]<<" "<< md[k]<<" "<< dzdx[k]<<" "<< rhs[k]<< endl;
//    }
//    writerxit1.close();


    sgn=0;

//////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////  START OF LOOP   ///////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////


    int convincr=0;
    double dif1;

    int warning=0;
    int ex=0;
    for (int k=1;k<ll;k++){ind[k]=0;}   
    
    while (dif>lim) {

    iter+=1;

    //Calculation of zx
    for (int k=1;k<=ll;k++){
        temp=0;
        for (int i=0;i<=k-1;i++){dummy[i]=((yy[i]-yy[k])/pow(xs[k]-xs[i],0.5));}
        dummy[k]=0;
        temp+=integrate(0,k,dummy);
        temp+=2*yy[k]*pow(xs[k],0.5);
        z[k]=-qq*temp;
          
    }
    z[0]=0;


    //Calculation of m
    for (int k=0;k<=ll;k++) {m[k]=(1.0-xs[k])*(1.0+2*hh*z[k]+kk*pow(z[k],2));}
    m[0]=1.0;
    m[ll]=0;

    

    ///////NOT NEEDED///////
    for (int k=0;k<ll;k++){md[k]=(m[k+1]-m[k])/dxx;}
    md[ll]=2*md[ll-1]-md[ll-2];//Linear interpolation
    ///////NOT NEEDED///////
   


    //Calculation of chain end monomer density and forcing chain end density to be zero instead of negative
    for (int k=0;k<ll;k++){
        temp=0;
        dummy[k]=0;
        for (int i=k+1;i<=ll;i++){dummy[i]=((m[i] - m[k])/pow(xs[i] - xs[k],1.5));}
        temp+=integrate(k,ll,dummy);
        chend[k]=qq*(0.5*temp-m[k]/pow(1.0-xs[k],0.5));
        chend2[k]=chend[k];
        if (chend[k]<0) {chend[k]=0;} 
    }
    chend[0]=2*chend[1]-chend[2];
    chend[ll]=2*chend[ll-1]-chend[ll-2];
    if (chend[ll]<0) {chend[ll]=0;}
    if (chend[0]<0) {chend[0]=0;}
    chend2[ll]=chend[ll];
    chend2[0]=chend[0];


    for  (int k=1;k<ll;k++) {
        if (chend[k]==0) { u1fin=k; break;}
    }
    for  (int k=ll2;k>1;k--) {
        if (chend[k]==0) { u2fin=k; break;}
    }

    //Calculation of sigma
    sig=0;
    for (int i=0;i<=ll;i++){dummy[i]=chend[i];}
    sig=integrate(0,ll,dummy);

    
    //Calculation of cumulative grafting density
    rhs[0]=0;
    for (int k=1;k<ll;k++){
        temp=0;
        for (int i=0;i<=k;i++){dummy[i]=chend[i];}
        temp+=integrate(0,k,dummy);
        rhs[k]=temp/sig;
    }
    rhs[ll]=1.;



    //Calculation of yy1 outside EEZ
    for (int i=1;i<ll;i++){
        if (chend[i]==0) continue;
        for (int j=1;j<=len;j++){
            if (rhs[i]<=cumu[j]){
                mtemp=(cumu[j]-cumu[j-1])/(step);
                ctemp=cumu[j]-mtemp*nn[j];
                yy1[i]=(rhs[i]-ctemp)/mtemp;
                break;
            }
        }
    }
    yy1[0]=0;
    yy1[ll]=nmax;
   

    for (int i=0;i<ll1;i++) {
        if (chend[i]==0) {continue;}
        yy[i]=yy[i]*r1+r*yy1[i];
            } //Mixing of solutions
    yy[ll]=nmax;
    yy[0]=0;



    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    //////////////////////////////   Calculating quantities inside EEZ   /////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////  


    for (int k=1;k<ll;k++){
        if (chend[k]!=0) {continue;}
        temp=0;
        dummy[k]=0;
        for (int i=k+1;i<=ll;i++){dummy[i]=((chend[i] - chend[k])/pow(xs[i] - xs[k],0.5));}
        temp+=integrate(k,ll,dummy);
        m[k]=-1.0/(qq*M_PI)*(temp+2*chend[k]*pow(1.0-xs[k],0.5));
    }
    
    m[ll]=0;//True only for the good solvent case
    m[0]=1.0; 

    if (kk!=0){
        for (int k=1;k<ll;k++) {
            if (chend[k]!=0) {continue;}
            z[k]=(-hh+pow(hh*hh-kk*(1.0-m[k]/(1.0-xs[k])),0.5))/kk;
        }

    }
    if (kk==0){
        for (int k=1;k<ll;k++) {
            if (chend[k]!=0) {continue;}
            z[k]=(m[k]/(1.0-xs[k])-1.0)/(2*hh);
        }
    }
    




    for (int k=0;k<ll;k++) {
        dzdx[k]=(z[k+1]-z[k])/dxx;
    }
    dzdx[ll]=2*dzdx[ll-1]-dzdx[ll-2];//Linear interpolation

   
    ////If EEZ is not next to the substrate use this////
    for (int k=2;k<=ll2;k++) {
        if (chend[k]=0) {continue;}
        temp=0;
        dummy[k]=0;
        for (int i=0;i<=k-1;i++) {dummy[i]=(z[i]-z[k])/pow(xs[k]-xs[i],1.5);}
        temp+=integrate(0,k,dummy);
        yy1[k]=pow(3.0/2.0,0.5)*(z[k]/(pow(xs[k],0.5))-0.5*temp);
    }

    yy1[0]=0;
    yy1[1]=(yy1[0]+yy1[2])/2.; //Linear interpolation
    yy1[ll]=nmax;



        ////If EEZ is next to the substrate use this////
//    for (int k=2;k<ll;k++) {
//        if (chend[k]!=0) {continue;}
//        temp=0;
//        temp+=(dzdx[1]-dzdx[k])/pow(xs[k]-xs[1],0.5)/2.0;
//        for (int i=2;i<=k-1;i++) {temp+=(dzdx[i]-dzdx[k])/pow(xs[k]-xs[i],0.5);}
//        temp=temp*dxx;
//        yy1[k]=-1.0/(qq*M_PI)*((dzdx[0]+dzdx[1])*(pow(xs[k],0.5)-pow(xs[k]-xs[1],0.5))+temp+2*dzdx[k]*pow(xs[k]-xs[1],0.5));

//    }
//    yy1[0]=0;
//    yy1[1]=(yy1[0]+yy1[2])/2.; //Linear interpolation
//    yy1[ll]=nmax;



   

    for (int i=0;i<ll1;i++) {
        if (chend[i]!=0) {continue;}
        yy[i]=yy[i]*r1+r*yy1[i];
        } //Mixing of solutions
    yy[ll]=nmax;
    yy[0]=0;


  

  
    

    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////// Exporting data ////////////////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////
    if (iter%10==0){
        for (int k=1;k<ll;k++) {chenddz[k]=chend[k]/dzdx[k];}
        stringstream rxit1;
        rxit1 << "temp.dat";
        ofstream writerxit1;
        writerxit1.open(rxit1.str().c_str());
        writerxit1 <<"#1.U  2.N1(U) 3.zx 4.m 5. Chain end dU 6.md 7.dzdu 8. RHS 9. Chain end dz 10. Chend2 dU "<< endl;
        for(int k=0;k<ll1;k++) {
        writerxit1 <<xs[k]<<" "<<yy[k]<<" "<<z[k]<<" "<<m[k]<<" "<< chend[k]<<" "<< md[k]<<" "<< dzdx[k]<<" "<< rhs[k]<<" "<< chenddz[k]<<" " <<  chend2[k] << endl;
        }
        writerxit1.close();
    }


    dif1=dif;
    temp=0.0;
    for (int i=1;i<=ll;i++){temp+=pow((yy[i]-yy1[i])/yy[i],2);}//Calculating convergence factor dif

    dif=temp*dxx;
    for (int i=1;i<=ll;i++){temp+=(pow((yy[i+1]-yy1[i+1]),2)+pow((yy[i]-yy1[i]),2));}//Calculating convergence factor dif
    dif2=temp*dxx;

    temp=0;
    for (int i=0;i<=ll2;i++){temp+=(m[i+1]+m[i])*(z[i+1]-z[i])/2;}
    perc=(temp/(sig)-1)*100;
    if (perc<0) {perc=-perc;}

    //Calculating the free energy

    //Entropical part
    ff1=0;
    for(int i=0;i<=ll2;i++) {ff1+=(z[i+1]*m[i+1]+z[i]*m[i])*dxx/2.0;}
    ff1=0.5*ff1;

    //Excluded volume part 
    ff2=0;
    for(int i=0;i<=ll2;i++) {ff2+=((1.0-xs[i+1])*m[i+1]+(1.0-xs[i])*m[i])*(z[i+1]-z[i])/2.0;}
    ff2=0.5*ff2;
    fftot=ff1+ff2;
    if (iter%10==0) cout<<"Convergence "<< dif<< " or " << dif2<< " iter "<< iter<< " H "<< hh<<" K "<< kk<<  " Perc. " << perc <<" sig "<< sig<<" Energy "<<fftot << " U1 "<< u1fin<<" U2 " << u2fin << endl ;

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



    //Calculation of average chain end distance
    meandis=0;
    for(int i=0;i<=ll2;i++) {meandis+=(chend[i+1]*z[i+1]+chend[i]*z[i])*dxx/2.0;}
    meandis=meandis/sig;

    for (int k=0;k<=ll2;k++){dzdx[k]=(z[k+1]-z[k])/dxx;}
    dzdx[ll]=2*dzdx[ll-1]-dzdx[ll-2]; //Linear interpolation

    for (int k=1;k<=ll;k++){chenddz[k]=chend[k]/dzdx[k];}
    chenddz[0]=2*chenddz[1]-chenddz[2]; //Linear interpolation
    if  (chenddz[0]<0)  {chenddz[0]=0;}

    // Calculation of pp
    temp=1;
    pp[0]=prob[0];
    for (int i=1;i<ll1;i++){
     for (int j=temp;j<len;j++){
       if (yy[i]<=nn[j]) {
         pp[i]=prob[j-1];
         temp=j;
         break;
       }
     }
    }
    pp[ll]=prob[len-1];

    double sgn0=0; //Counts how many points are unphysical dzdx<0
    double sgn1=0; //Counts how many points are unphysical eps(U)dU<0

    for (int i=1;i<ll1;i++){ if ( dzdx[i]<0 ) sgn0+=1;}
    sgn0=sgn0/ll*100.0;

    for (int i=1;i<ll1;i++){ if ( chend2[i]<0 ) sgn1+=1;}
    sgn1=sgn1/ll*100.0;



    if ( sgn!=3 ) {
        if (sgn0 >0 || sgn1>0 ) {sgn=2;}
    }

     //Cumulative density for plotting purposes
    for(int i=0;i<=ll;i++) { rhs2[i]=rhs[i];}



    //Calculation of distance from the substrate
    if (hh<0) {
    for (int k=0;k<=ll;k++){dis[k]=-z[k];}
    }
    if (hh>0) {
    for (int k=0;k<=ll;k++){dis[k]=z[k];}
    }

    //Calculating monomers
    temp=0;
    for (int i=0;i<=ll2;i++){temp+=(m[i+1]+m[i])*(z[i+1]-z[i])/2;}

    cout<< " MONOMERS everywhere: "<< temp<<endl;
    cout<< " Monomers expected: "<< sig<<endl;
    cout<< " Percentage Difference: " << (temp/(sig)-1)*100<<endl;


    //Calculating the free energy

    //Entropical part
    ff1=0;
    for(int i=0;i<=ll2;i++) {ff1+=(z[i+1]*m[i+1]+z[i]*m[i])*dxx/2.0;}
    ff1=0.5*ff1;

    //Excluded volume part //Need to change this as well
    ff2=0;
    for(int i=0;i<=ll2;i++) {ff2+=((1.0-xs[i+1])*m[i+1]+(1.0-xs[i])*m[i])*(z[i+1]-z[i])/2.0;}
    ff2=0.5*ff2;
    fftot=ff1+ff2;

    
    if (u2fin>u1fin) zezz=z[u2fin]-z[u1fin];

    if (u2fin<=u1fin) zezz=0;
    



    ostringstream ss1,ss2,ss3,ss4;
    ss1 <<fixed << setprecision(prec1)<<hh;
    ss2 <<fixed<< setprecision(prec2)<<kk;
    ss3 <<xs[u1fin];
    ss4 <<xs[u2fin];

    string title="H_"+ ss1.str() +"_K_"+ ss2.str()+"_U1_" + ss3.str()+"_U2_" + ss4.str()+".dat";

    stringstream rxit;
    rxit << title;
    ofstream writerxit;
    writerxit.open(rxit.str().c_str());
    writerxit <<"#1.U  2.dz/du(U) 3.z(U) 4.Distance(U) 5.N(U) 6.m(U) 7.Phi(U) 8. Prob 9.RHS 10.chend dz 11. chend dU 12.m'(u) 13. Chend2 (dU) 14. RHS2"<< endl;
    for(int k=0;k<ll1;k++) {
    writerxit <<xs[k]<<" "<<dzdx[k]<<" "<< z[k]<<" "<< dis[k]<<" "<< yy[k]<<" "<< m[k]<<" " <<1.0-xs[k]<<" " <<pp[k]<<" " <<rhs[k]<<" " <<chenddz[k]<<" " <<chend[k]<<" " <<md[k] << " " <<chend2[k]<< " " <<rhs2[k]<<endl;
    }

    writerxit.close();

    string title2="H_"+ ss1.str()+ "_K_" + ss2.str()+"_U1_" + ss3.str()+"_U2_" + ss4.str()+"_extras.dat";
    stringstream rxit2;
    rxit2 << title2;
    ofstream writerxit2;
    writerxit2.open(rxit2.str().c_str());

    writerxit2 <<"# 1.Sigma 2.Height 3.EEZ height 4.F_1 5.F_2 6.F_tot 7.Mean Chain end distance 8.Percentage error 9.Sign 10.Conv. factor 11. dzdx<0 rate 12. eps(U)<0 rate 13.U1 14.U2 15.z1 16.z2 17.Con2"<< endl;
    writerxit2 <<sig<<" "<<z[ll]<<" "<< zezz <<" "<< ff1<<" "<<ff2<<" "<< fftot <<" "<<meandis<<" "<<perc<<" "<<sgn<<" "<<dif<<" "<<sgn0<<" "<<sgn1<<" "<<xs[u1fin]<<" "<<xs[u2fin]<<" "<<z[u1fin]<<" "<<z[u2fin]<<" "<< dif2<<endl;
    writerxit2.close();
    




    return 0;
    }

/////////////////
///END OF MAIN///
/////////////////


double simpson(int p,int s,double dum[]) { //for p-s>=2 and (p-s) are even
    res=dum[p];
    for (int j=p+1;j<=s-1;j+=2) { res+=4*dum[j];}
    for (int j=p+2;j<=s-2;j+=2) { res+=2*dum[j];}
    res+=dum[s];
    res=res*dxx/3.0;
return res;
}

double integrate(int p,int s,double dummy[]) {  //Integrating using simpson rule from p to s 
    
    intervals=s-p;
    res=0;
    if ( intervals%2==0 && intervals>=2) {res2=simpson(p,s,dummy);}

    else if ( intervals%2==1 && intervals>=5) { 
        res2=simpson(p,s-2,dummy);
        res2+=3*dxx/8.0*(dummy[s-3]+3*dummy[s-2]+3*dummy[s-1]+dummy[s]);  
    }
    else if ( intervals%2==1 && intervals>=5) { 
        res2=simpson(p,s-2,dummy);
        res2+=3*dxx/8.0*(dummy[s-3]+3*dummy[s-2]+3*dummy[s-1]+dummy[s]);   //Simpson 3/8
    }
    else if ( intervals==3 ) { 
        res2=3*dxx/8.0*(dummy[s-3]+3*dummy[s-2]+3*dummy[s-1]+dummy[s]);   //Simpson 3/8
    }
    else if ( intervals==1 ) { 
        res2=dxx/2.0*(dummy[p]+dummy[s]);   //Trapezium rule
    }
return res2;
}

//double integrate(int p,int s,double dum[]) {  //Integrating using trapezium rule from p to s 
//    
//    intervals=s-p;
//    res2=0;
//    res2+=dum[p]/2.0;
//    for (int j=p+1;j<=s-1;j++)  res2+=dum[j];
//    res2+=dum[s]/2.0;
//    res2=res2*dxx;
//return res2;
//}
