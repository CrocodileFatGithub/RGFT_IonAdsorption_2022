/**********************************************************************/
/************************* length unit b0 *****************************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<time.h>


#define MaxIT 1e5           //Maximum iteration steps
#define Nx 500	//grid size
#define Nx_G 700	//grid size for solving Green's function in a larger space //


#define Pi 3.141592653589
#define Pi_sqrt pow(Pi,0.5)
#define Pi_2 Pi*2.0
#define Pi_4 Pi*4.0



void initW(double *wA,double *wB);
double freeE(double *wA,double *wB, double *phA,double *phB,double *eta);
double getConc(double *phlA,double *phlB,double *wA,double *wB);
double getConc_only_B(double *phlB,double *wB);
void solve_PB(double *phA, double *eta);
void solve_PB_linearized(double *phA, double *eta);

void sovDif_CR(double **g,double *w,int ns);
void sovDif_CR_brush(double **g,double *w,int ns,int sign);

void solve_eq_tridiag(int n,double *in,double *out,double **aij);
void solve_eq_tridiag_1st(int n,double *in,double *out,double **aij);
void solve_eq_tridiag_2nd(int n,double *in,double *out,double **aij);

void write_ph(double *phA,double *phB);
void write_W(double *wA,double *wB,double *eta);
void write_elec(double *pot_elec,double *rho_elec_plus,double *rho_elec_minus,double *rho_elec_polym);

void function_Erf();

void find_H_brush(double *phA);


void solve_Green(int n,double *gA,double *gB,double gC,double gD,int gj);
void solve_Green_0(int n,double *gA,double *gB,double gC,double gD,int gj);

void Simpson_integral(int n,double *h_simp,double *y_simp);





double dx,lx;
double dx_sq;
double c1;

double A_r;
double Sm1,Sm2,wopt,wcmp;

double Q1,Q2;


//double *wA,*wB,*eta,*phA,*phB;

double dens_graft;
double chi;
double Nm,p0,b0,v0;
double zs;
int Ns0;
double ds0;

double H0,V_p;
double H_brush;
int j_grafting_site;
double *rx;
double *dx_rx_plus,*dx_rx_minus;
double *rx_sq;

double q0,q0_sq;

double miu_s;

double wa0,wb0;
double free_elec_ion_bulk;

double rsqt;
double integ_cons;

int iter;

/// electric ///
double fc;
int Z_minus,Z_plus;
double *pot_elec,*rho_elec;
double *rho_elec_plus,*rho_elec_minus,*rho_elec_polym;
double **field_elec,*field_elec_sq;
double *eps_prof,*eps_r_prof;
double fugac_plus,fugac_minus;
double c0_plus,c0_minus;
double c0_scale;
double eps_0,eps_r_P,eps_r_S,eps_P,eps_S;

double delt_PS_v0;

double L_Deby_P,L_Deby_S,L_Bjer_S;
double multip_Deby,multip_Deby_y;

double Length,Temp,Charge,kbT;  // SI unit //


double rho_fix;
double a11,a12,a21,a22;
double b1,b2;
double det,det1,det2;
double A1,A2;


// Self energy //
double a_plus,a_minus;
double v_plus,v_minus;
double v_plus_ratio,v_minus_ratio;
double u1_plus,u1_minus;
double u2_plus,u2_minus;
double *u_plus,*u_minus;
int SelfEnergy_type;


double kappa_bulk;
double *kappa,*kappa_sq;  // inverse local Debye length //
double a_kap_Pi;  // a*kappa/Pi_sqrt //

int N_Erf;
double *x_Erf,*y_Erf,*y_Erfc;
int i_Erf;
double dx_Erf;

//double delt_u_plus,delt_u_minus;
//double c_lamb,c_miu;
//////////////////


double wopt_PB,Sm_PB,err_PB;
int MaxIT_PB;

double wopt_ADI,Sm_ADI;
int MaxIT_ADI;
///////////////


double tt_mask;
//////////////////////////////



//////////////////////
	double freeEnergy,freeOld;
	double freeW,freeU,freeS,free_elec,freeDiff;
	double free_elec_polym,free_elec_laplace,free_elec_ion;
	double free_eta;
/// Automatic ///
int i_fc,N_fc;
double fc_m,fc_M,delt_fc;
/////////////////////


double phB_bulk;

int PB_step;

double e1,e2,e3,e4,e5,e6,e7,e8,e9;


double eps_r_W,Delta_image;
double eps_ratio_WS;


/////// Green's function ////////
int G_Nk;  // discretization number in k-space //
double G_k_max;  // cutoff in k-space // 
double G_dk_log;
double *G_dk,*G_k;
double G_out;
double *u_plus_S,*u_minus_S;
double *u_plus_L,*u_minus_L;
double *rx_G;

double gk,gk_sq;

double *G_diff_k,*G_diff_k_exact;

double G_diff_k_sum;

int SelfEnergy_long;
/////////////////////////////////


///////// surface charge ////////
double Chg_surf;

/////////////////////////////////



char FEname[30],phname[30],phname_elec[30],Wname[30];

int main(int argc, char **argv)
{
	double *wA,*wB,*eta,*phA,*phB;
	int i,j,k,in,iseed=-3;
	int i1,i2;

	FILE *fp;
	char comment[201];
	time_t ts;
	iseed=time(&ts);
	srand48(iseed);

	wA=(double *)malloc(sizeof(double)*Nx);
	wB=(double *)malloc(sizeof(double)*Nx);
	phA=(double *)malloc(sizeof(double)*Nx);

	rx=(double *)malloc(sizeof(double)*Nx);


	dx_rx_plus=(double *)malloc(sizeof(double)*Nx);
	dx_rx_minus=(double *)malloc(sizeof(double)*Nx);

	rx_sq=(double *)malloc(sizeof(double)*Nx);


	phB=(double *)malloc(sizeof(double)*Nx);
	eta=(double *)malloc(sizeof(double)*Nx);


	
	pot_elec=(double *)malloc(sizeof(double)*Nx);
	rho_elec=(double *)malloc(sizeof(double)*Nx);
	rho_elec_plus=(double *)malloc(sizeof(double)*Nx);
	rho_elec_minus=(double *)malloc(sizeof(double)*Nx);
	rho_elec_polym=(double *)malloc(sizeof(double)*Nx);
	field_elec=(double **)malloc(sizeof(double)*Nx);
	for(i=0;i<Nx;i++)
	{
		field_elec[i]=(double *)malloc(sizeof(double)*2);
	}
	field_elec_sq=(double *)malloc(sizeof(double)*Nx);

	eps_prof=(double *)malloc(sizeof(double)*Nx);
	eps_r_prof=(double *)malloc(sizeof(double)*Nx);
	
	u_plus=(double *)malloc(sizeof(double)*Nx);
	u_minus=(double *)malloc(sizeof(double)*Nx);

	u_plus_S=(double *)malloc(sizeof(double)*Nx);
	u_minus_S=(double *)malloc(sizeof(double)*Nx);


	kappa=(double *)malloc(sizeof(double)*Nx);
	kappa_sq=(double *)malloc(sizeof(double)*Nx);




	/////// Error function ///////
	N_Erf=400000;
	dx_Erf=40.0/N_Erf;

	x_Erf=(double *)malloc(sizeof(double)*N_Erf);
	y_Erf=(double *)malloc(sizeof(double)*N_Erf);
	y_Erfc=(double *)malloc(sizeof(double)*N_Erf);

	function_Erf();

	//printf("Pi_sqrt=%10.4e\n",Pi_sqrt);

	/*
	fp=fopen("check_Erf.dat","w");
    for(i=0;i<N_Erf;i++)
    {
        fprintf(fp,"%10.3e %10.5e %10.5e\n",x_Erf[i],y_Erf[i],y_Erfc[i]);
        }
	fclose(fp);
	//exit(0);
	*/
	//////////////////////////////




	fp=fopen("ab.txt","r");
	fscanf(fp,"%d,%d,%d",&in,&SelfEnergy_type,&SelfEnergy_long);		//in=1: idens_graftuting configuration is given;
	fscanf(fp,"%lf,%lf,%lf",&fc_m,&fc_M,&delt_fc);
	fscanf(fp,"%lf,%lf,%lf",&chi,&lx,&Chg_surf);
	fscanf(fp,"%lf,%lf,%lf",&dens_graft,&Nm,&p0);
	fscanf(fp,"%d",&Ns0);
	fscanf(fp,"%lf,%lf,%lf",&eps_r_P,&eps_r_S,&eps_r_W);
	fscanf(fp,"%lf,%lf",&c0_plus,&c0_minus);
	fscanf(fp,"%d,%d",&Z_plus,&Z_minus);
	fscanf(fp,"%lf,%lf",&a_plus,&a_minus);
	fscanf(fp,"%lf,%lf",&Length,&Temp);
	fscanf(fp,"%s",FEname);		//output file name for parameters;
	fscanf(fp,"%s",phname);		//output file name for configuration;
	fscanf(fp,"%s",phname_elec);		//output file name for configuration;
	fscanf(fp,"%s",Wname);		//output file name for W field;
	fscanf(fp,"%lf",&A_r);
	fscanf(fp,"%lf,%lf",&wopt,&wcmp);
	fscanf(fp,"%lf,%lf",&Sm1,&Sm2);
	fscanf(fp,"%lf,%lf,%d",&wopt_PB,&Sm_PB,&MaxIT_PB);
	fscanf(fp,"%d",&PB_step);
		fscanf(fp,"%lf,%d",&G_k_max,&G_Nk);
	fclose(fp);






	N_fc=(int)((fc_M-fc_m)/delt_fc+1.0e-8)+1;
	printf("N_fc=%d\n",N_fc);


	fc=fc_m;



	Charge=1.6e-19;
	kbT=1.38e-23*Temp;

	c0_scale=6.022e23*1e3*pow(Length,3.0);

	c0_plus*=c0_scale;  // dimensionless cation concentration //
	c0_minus*=c0_scale;  // dimensionless anion concentration //
	eps_0=8.854e-12*kbT*Length/(Charge*Charge);  // dimensionless permittivity in vaccum //
	eps_P=eps_0*eps_r_P;  // dimensionless dielectric constant of polymer //
	eps_S=eps_0*eps_r_S;  // dimensionless dielectric constant of solvent //
	L_Bjer_S=1.0/(Pi_4*eps_0*eps_r_S);  // dimensionless Bjerrum length in solvent //
	L_Deby_P=sqrt(eps_0*eps_r_P/(Z_plus*Z_plus*c0_plus+Z_minus*Z_minus*c0_minus));  // dimensionless Debye length in polymer //
	L_Deby_S=sqrt(eps_0*eps_r_S/(Z_plus*Z_plus*c0_plus+Z_minus*Z_minus*c0_minus));  // dimensionless Debye length in solvent //

	kappa_bulk=1.0/L_Deby_S;


	b0=1.0;
	ds0=1.0*Nm/Ns0;

	//Chg_surf*=b0*b0;



	v0=pow(b0,3.0)/p0;

	V_p=Nm*v0;
	H0=V_p*dens_graft;



	v_plus=4.0*Pi/3*pow(a_plus,3.0);
	v_minus=4.0*Pi/3*pow(a_minus,3.0);


	v_plus_ratio=v_plus/v0;
	v_minus_ratio=v_minus/v0;


	Delta_image=(eps_r_S-eps_r_W)/(eps_r_S+eps_r_W);
	eps_ratio_WS=eps_r_W/eps_r_S;

	//printf("eps_ratio_WS=%10.3e\n",eps_ratio_WS); exit(0);



	dx=lx/Nx;
	dx_sq=dx*dx;

	c1=H0/lx;

	j_grafting_site=0; //(int)(0.10/dx);

	//printf("j_grafting_site=%d\n",j_grafting_site);exit(0);


	//integ_cons=Pi_4*dx/v0;  // Spherical coordinate //
	integ_cons=dx/v0;



	/*
	miu_s=-1.0; //-v0*(c0_plus+c0_minus);  // !!!!!!!!!!!!!!! //
	zs=exp(miu_s);   //  exp(beta*miu_s)  //
	*/

	phB_bulk=1.0-v_plus*c0_plus-v_minus*c0_minus;
	zs=phB_bulk*exp(-phB_bulk);
	miu_s=log(zs);


	delt_PS_v0=0.5*(eps_P-eps_S)*v0;

	//q0_sq=q0*q0;

	/*
	u1_minus=Z_minus*Z_minus/eps_r_P/a_minus*28.47;
	u1_plus=Z_plus*Z_plus/eps_r_P/a_plus*28.47;
	u2_minus=Z_minus*Z_minus/eps_r_S/a_minus*28.47;
	u2_plus=Z_plus*Z_plus/eps_r_S/a_plus*28.47;
	*/


	
	a_kap_Pi=a_plus*kappa_bulk/Pi_sqrt;
	i_Erf=(int)(a_kap_Pi/dx_Erf);

	u2_plus=0.0; //1.0/a_plus;   // Born term //
	u2_plus-=kappa_bulk*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	u2_plus*=Z_plus*Z_plus/eps_r_S*28.47;


	a_kap_Pi=a_minus*kappa_bulk/Pi_sqrt;
	i_Erf=(int)(a_kap_Pi/dx_Erf);

	u2_minus=0.0; //1.0/a_minus;   // Born term //
	u2_minus-=kappa_bulk*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	u2_minus*=Z_minus*Z_minus/eps_r_S*28.47;

	//printf("u2_plus=%10.3e,u2_minus=%10.3e\n",u2_plus,u2_minus);  exit(0);
	


	///////////// point charge //////////////
	/*
	u2_plus=-kappa_bulk*Z_plus*Z_plus/eps_r_S*28.47;
	u2_minus=-kappa_bulk*Z_minus*Z_minus/eps_r_S*28.47;
	*/
	////////////////////////////////////////



	////////////// Green's function /////////////
	G_dk_log=log(G_k_max)/G_Nk;  //printf("G_dk_log=%10.4e\n",G_dk_log); exit(0);
	G_k=(double *)malloc(sizeof(double)*G_Nk);
	G_dk=(double *)malloc(sizeof(double)*G_Nk);

	G_diff_k=(double *)malloc(sizeof(double)*G_Nk);
	G_diff_k_exact=(double *)malloc(sizeof(double)*G_Nk);

	for(k=0;k<G_Nk;k++)
	{
		G_k[k]=exp(k*G_dk_log)-1.0; //printf("%d %10.4e\n",k,G_k[k]);
	}

	for(k=0;k<G_Nk-1;k++)
	{
		G_dk[k]=G_k[k+1]-G_k[k]; //printf("%d %10.4e\n",k,G_dk[k]);
	}
	//exit(0);


	u_plus_L=(double *)malloc(sizeof(double)*Nx);
	u_minus_L=(double *)malloc(sizeof(double)*Nx);

	rx_G=(double *)malloc(sizeof(double)*Nx_G);
	for(i=0;i<Nx_G;i++)
	{
		rx_G[i]=i*dx;
	}
	/////////////////////////////////////////////



	if(SelfEnergy_type==1)
	{
		/*
		fugac_plus=c0_plus*exp(u2_plus);
		fugac_minus=c0_minus*exp(u2_minus);
		*/
		
		fugac_plus=c0_plus*exp(u2_plus-v_plus_ratio*phB_bulk);
		fugac_minus=c0_minus*exp(u2_minus-v_plus_ratio*phB_bulk);
		
	}
	else
	{
		fugac_plus=c0_plus*exp(-v_plus_ratio*phB_bulk);
		fugac_minus=c0_minus*exp(-v_plus_ratio*phB_bulk);
	}


	for(i=0;i<Nx;i++)
	{
		rx[i]=i*dx;
		rx_sq[i]=rx[i]*rx[i];
	}


	for(i=1;i<Nx;i++)   // 1D spherical coordinate //
	{
		dx_rx_plus[i]=1.0+dx/rx[i];

		if(i==1)
		{
			dx_rx_minus[i]=1.0-(dx+1e-12)/rx[i];   //  for 1-dx/rx[1] sightly bias 0 //
		}
		else
		{
			dx_rx_minus[i]=1.0-dx/rx[i];
		}
	}



	/*
	free_elec_ion_bulk=0.0;
	for(i=0;i<Nx;i++)
	{
		free_elec_ion_bulk+=integ_cons[i];
	}
	free_elec_ion_bulk*=-(miu_s+1.0)*dx/v0;
	*/

	free_elec_ion_bulk=0.0;
	for(i=0;i<Nx;i++)
	{
		free_elec_ion_bulk-=(c0_plus+c0_minus);
	}
	free_elec_ion_bulk*=integ_cons*v0;





	//**************************definition of surface field and confinement***********************
	for(i=0;i<Nx;i++)
	{
		pot_elec[i]=0.0;
	}
	///////////////////////////////////////////////////////////////////////


	/***************Initialize wA, wB******************/
	if(in==0)initW(wA,wB);
	else if(in==1)
	{
	fp=fopen("pha.dat","r");

	    for(i=0;i<Nx;i++)
		{
		fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			phA[i]=e2;
			phB[i]=e3;

			eps_prof[i]=(phA[i]*eps_P+phB[i]*eps_S)/(phA[i]+phB[i]);

			/*
			wB[i]=-log(1.0/zs*(1.0-phA[i]));
			wA[i]=wB[i]+chi*(1.0-2.0*phA[i]);

			wA[i]*=(1.0+A_r*(drand48()-0.5));
			wB[i]*=(1.0+A_r*(drand48()-0.5));
			*/

			wA[i]=chi*phB[i]-fc*pot_elec[i];
			wA[i]-=delt_PS_v0*field_elec_sq[i];
			wB[i]=chi*phA[i];
			//wA[i]+=wa0;

			wA[i]*=(1.0+A_r*(drand48()-0.5));
			wB[i]*=(1.0+A_r*(drand48()-0.5));
		}
	}
    else if(in==2)
	{
		fp=fopen("W.dat","r");

	    for(i=0;i<Nx;i++)
		{
		fscanf(fp,"%lf %lf %lf %lf",&e1,&e2,&e3,&e4);

			wA[i]=e1*(1.0+A_r*(drand48()-0.5));
			wB[i]=e2*(1.0+A_r*(drand48()-0.5));
			eta[i]=e3*(1.0+A_r*(drand48()-0.5));
			pot_elec[i]=e4*(1.0+A_r*(drand48()-0.5));
		}

		///// get electric field /////
		for(i=0;i<Nx;i++)
		{
			if((i>0)&&(i<Nx-1))
			{
				i1=i-1;
				i2=i+1;
				field_elec[i][0]=0.5*(pot_elec[i1]-pot_elec[i2])/dx;
			}
		}

		i=0;i=i;i2=i+1;
		field_elec[i][0]=field_elec[i2][0];

		i=Nx-1;i=i;i2=i-1;
		field_elec[i][0]=field_elec[i2][0];


		for(i=0;i<Nx;i++)
		{
			field_elec_sq[i]=field_elec[i][0]*field_elec[i][0];
							  //+field_elec[i][1]*field_elec[i][1];
		}

		if(fc==0)
		{
			for(i=0;i<Nx;i++)
			{
				pot_elec[i]=0.0;
				field_elec[i][0]=0.0;  //field_elec[i][1]=0.0;
				field_elec_sq[i]=0.0;
			}
		}


		if(SelfEnergy_type==1)
		{

			fp=fopen("dens_x-axis.dat","r");
			for(i=0;i<Nx;i++)
			{

				fscanf(fp,"%lf %lf %lf %lf %lf %lf %lf %lf %lf\n",&e1,&e2,&e3,&e4,&e5,&e6,&e7,&e8,&e9);

				//rx[i]=e1;
				phA[i]=e2;
				phB[i]=e3;
				pot_elec[i]=e4;
				rho_elec_plus[i]=e5*c0_scale;
				rho_elec_minus[i]=e6*c0_scale;
				rho_elec[i]=e7*c0_scale;
				u_plus[i]=e8;
				u_minus[i]=e9;

				//printf("phA[i]=%10.4e,u_plus[i]=%10.4e\n",phA[i],u_plus[i]);

			}
			fclose(fp);
		}

	}
	else if(in==3)
	{
		for(i=0;i<Nx;i++)
		{
			phA[i]=0.0;phB[i]=1.0;
		}

	    for(i=0;i<Nx;i++)
		{

    		if(rx[i]>=1.0&&rx[i]<=H0+1.0)  // with a depletion layer //
    		//if(rx[i]>lx/2-H0&&rx[i]<=lx/2+H0)  // with a depletion layer //
			{
				phA[i]=1.0;phB[i]=0.0;
			}
			else
			{
				phA[i]=0.0;phB[i]=1.0;
			}


			//eps_prof[i]=phA[i]*eps_P+(1.0-phA[i])*eps_S;

			eps_prof[i]=(phA[i]*eps_P+phB[i]*eps_S)/(phA[i]+phB[i]);

			wA[i]=chi*phB[i]-fc*pot_elec[i];
			wA[i]-=delt_PS_v0*field_elec_sq[i];
			wB[i]=chi*phA[i];

			wA[i]*=(1.0+A_r*(drand48()-0.5));
			wB[i]*=(1.0+A_r*(drand48()-0.5));

		}
	}
	else if(in==4)
	{

			fp=fopen("check_PB_with_selfenergy.dat","r");
			for(i=0;i<Nx;i++)
			{

				fscanf(fp,"%lf %lf %lf %lf %lf %lf %lf %lf %lf\n",&e1,&e2,&e3,&e4,&e5,&e6,&e7,&e8,&e9);

				rx[i]=e1;
				phA[i]=e2;
				phB[i]=e3;
				pot_elec[i]=e4;
				rho_elec_plus[i]=e5*c0_scale;
				rho_elec_minus[i]=e6*c0_scale;
				rho_elec[i]=e7*c0_scale;
				u_plus[i]=e8;
				u_minus[i]=e9;

				//printf("phA[i]=%10.4e,u_plus[i]=%10.4e\n",phA[i],u_plus[i]);

			}
			fclose(fp);

			eps_prof[i]=(phA[i]*eps_P+phB[i]*eps_S)/(phA[i]+phB[i]);



			fp=fopen("check_PB_with_selfenergy_old.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],phB[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);

			//exit(0);

	}
	///////////////////////////////////////////////////////////////////////



	for(i_fc=0;i_fc<N_fc;i_fc++)
	{
		fc=fc_m+i_fc*delt_fc;
		printf("fc=%lf\n",fc);


		//////////////////////////
    	fp=fopen(FEname,"w");
    	fprintf(fp,"chi=%10.4e,Nm=%10.4e\n",chi,Nm);
    	fprintf(fp,"fc_m=%10.3e,fc_M=%10.3e,delt_fc=%10.3e\n", fc_m,fc_M,delt_fc);
    	fprintf(fp,"fc=%10.3e,Chg_surf=%10.3e\n",fc,Chg_surf);
    	fprintf(fp,"L_Deby_P=%10.4e,L_Deby_S=%10.4e,L_Bjer_S=%10.4e\n",L_Deby_P,L_Deby_S,L_Bjer_S);
    	fprintf(fp,"H0=%10.4e,V_p=%10.4e,dens_graft=%10.4e\n",H0,V_p,dens_graft);
		fprintf(fp,"lx=%10.4e,Nx=%d,dx=%10.4e\n",lx,Nx,dx);
		fprintf(fp,"Ns0=%d,ds0=%10.4e\n",Ns0,ds0);
		fprintf(fp,"b0=%10.4e,v0=%10.4e,p0=%10.7e\n",b0,v0,p0);
		fprintf(fp,"c0_plus=%10.4e,c0_minus=%10.4e\n",c0_plus,c0_minus);
		fprintf(fp,"Z_plus=%d,Z_minus=%d\n",Z_plus,Z_minus);
		fprintf(fp,"a_plus=%10.3e,a_minus=%10.3e\n",a_plus,a_minus);
		fprintf(fp,"v_plus=%10.3e,v_minus=%10.3e\n",v_plus,v_minus);
		fprintf(fp,"v_plus_ratio=%10.3e,v_minus_ratio=%10.3e\n",v_plus_ratio,v_minus_ratio);
		fprintf(fp,"eps_r_P=%10.4e,eps_r_S=%10.4e,eps_r_W=%10.4e\n",eps_r_P,eps_r_S,eps_r_W);
		fprintf(fp,"eps_P=%10.4e,eps_S=%10.4e\n",eps_P,eps_S);
		fprintf(fp,"phB_bulk=%10.5e\n",phB_bulk);
		fprintf(fp,"miu_s=%10.3e,zs=%10.7e\n",miu_s,zs);
		fprintf(fp,"A_r=%10.3e\n",A_r);
		fprintf(fp,"wopt=%10.3e,wcmp=%10.3e\n",wopt,wcmp);
		fprintf(fp,"Sm1=%10.4e,Sm2=%10.4e\n",Sm1,Sm2);
		fprintf(fp,"wopt_PB=%10.4e,Sm_PB=%10.4e,MaxIT_PB=%d\n",wopt_PB,Sm_PB,MaxIT_PB);
		fprintf(fp,"PB_step=%d\n",PB_step);
		//fprintf(fp,"u1_plus=%10.3e,u1_minus=%10.3e\n",u1_plus,u1_minus);
		fprintf(fp,"kappa_bulk=%10.4e,u2_plus=%10.4e,u2_minus=%10.4e\n",kappa_bulk,u2_plus,u2_minus);
		fprintf(fp,"eps_r_W=%10.4e,Delta_image=%10.4e\n",eps_r_W,Delta_image);
			fprintf(fp,"G_k_max=%10.2e,G_Nk=%d\n",G_k_max,G_Nk);
		if(in==0)fprintf(fp, "Random initial\n");
		    if(in==1)fprintf(fp, "Read pha initial\n");
		if(in==2)fprintf(fp, "Read W initial\n");
		if(in==3)
		{
    		fprintf(fp,"H0=%10.2e\n",H0);
    	}
		if(SelfEnergy_type==0)fprintf(fp, "without self energy\n");
		if(SelfEnergy_type==1)fprintf(fp, "with self energy\n");
		fclose(fp);
		//////////////////////////

		printf("parameter over\n");



		freeE(wA,wB,phA,phB,eta);



		/*
		FILE *fp=fopen("Sequential_results(fc,lx,F,U,S,F_eta,F_elec,iter).dat","a");
		fprintf(fp,"%10.4e %10.4e %10.6e %10.6e %10.6e %10.6e %10.6e %d\n",
		 	fc,lx,freeEnergy,freeU,freeS+freeW,free_eta,free_elec,iter);
		fclose(fp);

		fp=fopen("Sequential_results_2(fc,polym,laplace,ion).dat","a");
		fprintf(fp,"%10.4e %10.6e %10.6e %10.6e\n",
			fc,free_elec_polym,free_elec_laplace,free_elec_ion);
		fclose(fp);

		fp=fopen("Sequential_results_3(fc,phi[x=0],Rg).dat","a");
		fprintf(fp,"%10.4e %10.6e %10.6e\n",fc,phA[0],Rg);
		fclose(fp);

		fp=fopen("Sequential_results_4(dens_x-axis).dat","a");
		//fprintf(fp,"fc=%10.3e\n",fc);
		for(i=0;i<Nx;i++)
		{
	
			fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
				rx[i],phA[i],phB[i],pot_elec[i],rho_elec_plus[i],rho_elec_minus[i],rho_elec_polym[i]);
		}
		fprintf(fp,"\n");
		fclose(fp);
		*/

	}
	/*
	fp=fopen("Sequential_results(fc,lx,F,U,S,F_elec,iter).dat","a");
		fprintf(fp,"\n");
	fclose(fp);

	fp=fopen("Sequential_results_2(fc,polym,laplace,ion).dat","a");
		fprintf(fp,"\n");
	fclose(fp);

	fp=fopen("Sequential_results_3(fc,phi[x=0],Rg).dat","a");
		fprintf(fp,"\n");
	fclose(fp);

	fp=fopen("Sequential_results_4(dens_x-axis).dat","a");
		fprintf(fp,"\n");
	fclose(fp);
	*/

	/////// auto series over //////





	free(wA);
	free(wB);

	free(phA);
	free(phB);

	free(eta);

	free(rx);

	free(dx_rx_plus);
	free(dx_rx_minus);

	free(rx_sq);

	free(pot_elec);
	free(rho_elec);
	free(rho_elec_plus);
	free(rho_elec_minus);
	free(rho_elec_polym);

	for(i=0;i<Nx;i++)
	{
		free(field_elec[i]);
	}
	free(field_elec);

	free(field_elec_sq);

	free(eps_prof);
	free(eps_r_prof);
	free(u_plus);
	free(u_minus);

	free(kappa);
	free(kappa_sq);
	free(x_Erf);
	free(y_Erf);
	free(y_Erfc);


	free(u_plus_S);
	free(u_minus_S);

	free(u_plus_L);
	free(u_minus_L);

	free(G_k);
	free(G_dk);
	free(rx_G);

	free(G_diff_k);

	free(G_diff_k_exact);

	/*
	free(Lagrang_denom);
	free(Lagrang_denom_sign);
	free(x_interp);
	free(y_interp);
	*/

}

//********************Output configuration******************************

void write_ph(double *phA,double *phB)
{
	int i,j,k;

	FILE *fp=fopen(phname,"w");

	for(i=0;i<Nx;i++)
	{
		fprintf(fp,"%10.3e %10.5e %10.5e\n",rx[i],phA[i],phB[i]);
	}

	fclose(fp);
}


void write_elec(double *pot_elec,double *rho_elec_plus,double *rho_elec_minus,double *rho_elec_polym)
{
	int i,j,k;

	FILE *fp=fopen(phname_elec,"w");

	for(i=0;i<Nx;i++)
	{
		fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e\n",rx[i],pot_elec[i],rho_elec_plus[i],rho_elec_minus[i],rho_elec_polym[i]);
	}

	fclose(fp);
}


void write_W(double *wA,double *wB,double *eta)
{
	int i,j,k;

	FILE *fp=fopen(Wname,"w");

	for(i=0;i<Nx;i++)
	{
		fprintf(fp,"%10.9e %10.9e %10.9e %10.9e\n",wA[i],wB[i],eta[i],pot_elec[i]);
	}

	fclose(fp);
}

void initW(double *wA,double *wB)
{
	int i,j,k;

	for(i=0;i<Nx;i++)
	{
		wA[i]=chi*(1-c1)*(1.0+A_r*(drand48()-0.5));
		wB[i]=chi*c1*(1.0+A_r*(drand48()-0.5));
	}

}


//*************************************main loop****************************************

double freeE(double *wA,double *wB,double *phA,double *phB,double *eta)
{
	int i,j,k,maxIter;
	int is;

	double UAB;
	double psum,fpsum;
	double *waDiff,*wbDiff,inCompMax,*psuC;

	double phA_M,phB_M;

	double epsAB_phAB_delt_psi;
	
	
        double *wAnew, *wBnew, err;

		psuC=(double *)malloc(sizeof(double)*Nx);

		waDiff=(double *)malloc(sizeof(double)*Nx);
		wbDiff=(double *)malloc(sizeof(double)*Nx);
		wAnew=(double *)malloc(sizeof(double)*Nx);
		wBnew=(double *)malloc(sizeof(double)*Nx);



    	maxIter=MaxIT;


    iter=0;		

	freeEnergy=0.0;
	
	do
	{
        iter=iter+1;


        getConc(phA,phB,wA,wB);

        ///////////////// no polymer ////////////////
        /*
        getConc_only_B(phB,wB);
        for(i=0;i<Nx;i++)
        {
        	phA[i]=0.0;
        }
        dens_graft=0.0;
        Q1=1.0;
        */
        ////////////////////////////////////////////



        for(i=0;i<Nx;i++)
        {

         	eps_r_prof[i]=(phA[i]*eps_r_P+phB[i]*eps_r_S)/(phA[i]+phB[i]);  // eps_r //
         	//printf("eps_r_prof[i]=%10.3e\n",eps_r_prof[i]); exit(0);

        	eps_prof[i]=eps_0*eps_r_prof[i];  // eps_r*eps_0 //
        }


        /**************************************** PB ****************************************/
        //if(fc!=0)
        //{

        	if(iter%PB_step==0)
        	{
        		solve_PB(phA,eta);
        		//solve_PB_linearized(phA,eta);
        	}
        	//exit(0);  // check //


        	/*
        	FILE *fp=fopen("check_PB_with_selfenergy.dat","w");
			for(i=0;i<Nx;i++)
			{
				phA[i]=0.0;

				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],phB[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);

			fp=fopen("selfenergy_S_and_L.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[i],u_plus_L[i]);
			}
			fclose(fp);

			exit(0);
			*/

        //}
        /************************************** PB over **************************************/


		

		freeW=0.0;
		freeU=0.0;
		freeS=0.0;
		free_elec_polym=0.0;
		free_elec_laplace=0.0;
		free_elec_ion=0.0;
		free_eta=0.0;
		inCompMax=0.0;


        	for(i=0;i<Nx;i++)
			{

                epsAB_phAB_delt_psi=delt_PS_v0*field_elec_sq[i]/(phA[i]+phB[i])/(phA[i]+phB[i]);

                
                eta[i]=0.5*(wA[i]+wB[i]-chi*(1.0-v_plus*rho_elec_plus[i]-v_minus*rho_elec_minus[i])
                +fc*pot_elec[i]+epsAB_phAB_delt_psi*(phB[i]-phA[i]));
                

                psum=1.0-phA[i]-phB[i]-v_plus*rho_elec_plus[i]-v_minus*rho_elec_minus[i];

                //eta[i]-=wcmp*psum;


				fpsum=fabs(psum);
				if(fpsum>inCompMax)inCompMax=fpsum;

                wAnew[i]=chi*phB[i]+eta[i]-fc*pot_elec[i]-epsAB_phAB_delt_psi*phB[i];
                wBnew[i]=chi*phA[i]+eta[i]+epsAB_phAB_delt_psi*phA[i];


                waDiff[i]=wAnew[i]-wA[i];
                wbDiff[i]=wBnew[i]-wB[i];

                waDiff[i]-=wcmp*psum;
				wbDiff[i]-=wcmp*psum;

				freeU+=chi*phA[i]*phB[i];
                freeW-=(wA[i]*phA[i]+wB[i]*phB[i]);

                free_elec_polym-=fc/v0*phA[i]*pot_elec[i];
                free_elec_laplace-=0.5*eps_prof[i]*field_elec_sq[i];
                free_elec_ion-=(rho_elec_plus[i]+rho_elec_minus[i]);

                free_eta-=eta[i]*(1.0-phA[i]-phB[i]);

        	}

			freeU*=integ_cons;
			freeW*=integ_cons;
			free_eta*=integ_cons;

			free_elec_polym*=integ_cons*v0;
			free_elec_laplace*=integ_cons*v0;
			free_elec_ion*=integ_cons*v0;
			free_elec_ion-=free_elec_ion_bulk;



			free_elec=free_elec_polym+free_elec_laplace+free_elec_ion;

			freeS=-zs*Q2-dens_graft*log(Q1);


		freeOld=freeEnergy;
		freeEnergy=freeU+freeW+freeS+free_eta+free_elec;  //+free_elec_ion_bulk

                
			for(i=0;i<Nx;i++)
			{
				wA[i]+=wopt*waDiff[i];
                wB[i]+=wopt*wbDiff[i];
			}


			freeDiff=fabs((freeEnergy-freeOld)/freeEnergy);
 
        	if(iter%10==0||iter>=maxIter)
        	{


        		find_H_brush(phA);


			FILE *fp=fopen("printout.dat","w");
			fprintf(fp,"%d %10.3e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.3e\n",
				iter,lx,freeEnergy,freeU,freeW+freeS,free_eta,free_elec,freeDiff,inCompMax,err_PB,H_brush);
			fclose(fp);

			fp=fopen("Iteration_sequence.dat","a");
			fprintf(fp,"%d %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.3e\n",
				iter,freeEnergy,freeU,freeW+freeS,freeW,freeS,free_eta,free_elec,freeDiff,inCompMax,err_PB,H_brush);
			fclose(fp);

			/*
			fp=fopen("printout_U-TS.dat","a");
			fprintf(fp,"%10.3e %10.8e %10.8e %10.8e %10.8e %10.8e \n",
				lx,freeEnergy,freeU,freeW+freeS,free_eta,free_elec);
			fclose(fp);

			fp=fopen("printout_F_elec.dat","a");
			fprintf(fp,"%10.3e %10.8e %10.8e %10.8e %10.8e \n",
				lx,free_elec,free_elec_polym,free_elec_laplace,free_elec_ion);
			fclose(fp);
			*/

			fp=fopen("dens_x-axis.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],phB[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);

			fp=fopen("selfenergy_S_and_L.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[i],u_plus_L[i]);
			}
			fclose(fp);


			}



			if(SelfEnergy_type==0||SelfEnergy_long==0)
			{
				if(iter%50==0)printf(" %5d : %.5e, %.5e, %.5e\n",iter, freeEnergy, freeDiff, inCompMax);

				if(iter%500==0)
				{
					write_ph(phA,phB);
					write_W(wA,wB,eta);
					write_elec(pot_elec,rho_elec_plus,rho_elec_minus,rho_elec_polym);

				
					FILE *fp=fopen("field_elec.dat","w");
					for(i=0;i<Nx;i++)
					{
			
						fprintf(fp,"%10.3e %10.4e\n",
							rx[i],field_elec[i][0]);
					}
					fclose(fp);	
				}
			}
			else
			{
				if(iter%1==0)printf(" %5d : %.5e, %.5e, %.5e\n",iter, freeEnergy, freeDiff, inCompMax);

				if(iter%20==0)
				{
					write_ph(phA,phB);
					write_W(wA,wB,eta);
					write_elec(pot_elec,rho_elec_plus,rho_elec_minus,rho_elec_polym);

				
					FILE *fp=fopen("field_elec.dat","w");
					for(i=0;i<Nx;i++)
					{
			
						fprintf(fp,"%10.3e %10.4e\n",
							rx[i],field_elec[i][0]);
					}
					fclose(fp);	
				}
			}



		}while(iter<maxIter&&(inCompMax>Sm1||freeDiff>Sm2||err_PB>Sm_PB||iter<230));

			write_ph(phA,phB);
			write_W(wA,wB,eta);
			write_elec(pot_elec,rho_elec_plus,rho_elec_minus,rho_elec_polym);


			find_H_brush(phA);


			FILE *fp=fopen("printout.dat","w");
			fprintf(fp,"%d %10.3e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.3e\n",
				iter,lx,freeEnergy,freeU,freeW+freeS,free_eta,free_elec,freeDiff,inCompMax,err_PB,H_brush);
			fclose(fp);

			fp=fopen("Iteration_sequence.dat","a");
			fprintf(fp,"%d %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.3e\n",
				iter,freeEnergy,freeU,freeW+freeS,freeW,freeS,free_eta,free_elec,freeDiff,inCompMax,err_PB,H_brush);
			fclose(fp);

			/*
			fp=fopen("printout_U-TS.dat","a");
			fprintf(fp,"%10.3e %10.8e %10.8e %10.8e %10.8e %10.8e\n",
				lx,freeEnergy,freeU,freeW+freeS,free_eta,free_elec);
			fclose(fp);

			fp=fopen("printout_F_elec.dat","a");
			fprintf(fp,"%10.3e %10.8e %10.8e %10.8e %10.8e \n",
				lx,free_elec,free_elec_polym,free_elec_laplace,free_elec_ion);
			fclose(fp);
			*/

			fp=fopen("dens_x-axis.dat","w");
			for(i=0;i<Nx;i++)
			{
		
				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],phB[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);

			fp=fopen("selfenergy_S_and_L.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[i],u_plus_L[i]);
			}
			fclose(fp);


			fp=fopen("field_elec.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e\n",
					rx[i],field_elec[i][0],field_elec[i][1]);
			}
			fclose(fp);


	free(psuC);
	free(waDiff);
	free(wbDiff);

    free(wAnew);
    free(wBnew);

    //free(del);
    //free(outs);

	//return freeDiff;
}



double getConc(phlA,phlB,wA,wB)
	double *phlA,*phlB;
	double *wA,*wB;
{
	int i,j,k,iz,is;
	int ZDIMM;
	double **qA,**qcA;
	double fflA,fflB;


	ZDIMM=Ns0+1;

	//////////////////////// Polymer //////////////////////////
	qA=(double **)malloc(sizeof(double)*Nx);
	qcA=(double **)malloc(sizeof(double)*Nx);
	for(i=0;i<Nx;i++)
	{
		qA[i]=(double *)malloc(sizeof(double)*ZDIMM);
		qcA[i]=(double *)malloc(sizeof(double)*ZDIMM);
	}

	//sovDif_CR(qA,wA,Ns0);

	sovDif_CR_brush(qA,wA,Ns0,1);
	sovDif_CR_brush(qcA,wA,Ns0,-1);


	/*
	FILE *fp=fopen("check_qA.dat","w");
    for(is=0;is<=Ns0;is++)
       	{
       	i=0;
        fprintf(fp,"%d %10.6e\n",is,qA[i][is]);
    }
	fclose(fp);
	exit(0);
	*/


	/*
	FILE *fp=fopen("check_Q1.dat","w");
	for(iz=0;iz<=Ns0/2;iz++)
	{

		Q1=0.0;
		for(i=0;i<Nx;i++)
		{
			Q1+=qA[i][iz]*qcA[i][iz];
		}
		Q1*=integ_cons;

		fprintf(fp,"%d %10.7e\n",iz,Q1);
	}
	fclose(fp);
	exit(0);
	*/
	



	Q1=0.0;
	//iz=Ns0/2;
	for(i=0;i<Nx;i++)
	{
		Q1+=qA[i][Ns0];
		//Q1+=qA[i][iz]*qA[i][Ns0-iz];
	}
	Q1*=integ_cons;

	fflA=dens_graft*ds0/Q1;


	for(i=0;i<Nx;i++)
	{
		phlA[i]=0.0;

		for(iz=0;iz<=Ns0;iz++)
		{
			if(iz==0||iz==Ns0)phlA[i]+=(0.50*qA[i][iz]*qcA[i][iz]);
			else phlA[i]+=(qA[i][iz]*qcA[i][iz]);
		}

		phlA[i]*=fflA;
	}

	for(i=0;i<Nx;i++)
	{
		free(qA[i]);
		free(qcA[i]);
	}
	free(qA);
	free(qcA);
  	///////////////////////////////////////////////////////////



  	//////////////////////// Solvent //////////////////////////
  	Q2=0.0;
  	for(i=0;i<Nx;i++)
  	{
  
  		phlB[i]=zs*exp(-wB[i]);
  		Q2+=exp(-wB[i]);
  	}
  	Q2*=integ_cons;
  	///////////////////////////////////////////////////////////

}


double getConc_only_B(phlB,wB)
	double *phlB;
	double *wB;
{
	int i;
	double fflB;


  	//////////////////////// Solvent //////////////////////////
  	Q2=0.0;
  	for(i=0;i<Nx;i++)
  	{
  		phlB[i]=zs*exp(-wB[i]);
  		Q2+=exp(-wB[i]);
  	}
  	Q2*=integ_cons;
  	///////////////////////////////////////////////////////////

}



void sovDif_CR(double **g,double *w,int ns)
{
    int i,j,k,is;
	double *Aq,*Bq;
	double *func_in,*func_out,**Mij;
	int ZDIMM;

	Aq=(double *)malloc(sizeof(double)*Nx);
	Bq=(double *)malloc(sizeof(double)*Nx);
	func_in=(double *)malloc(sizeof(double)*Nx);
	func_out=(double *)malloc(sizeof(double)*Nx);

	Mij=(double **)malloc(sizeof(double)*Nx);
  	for(i=0;i<Nx;i++)
  	{
    	Mij[i]=(double *)malloc(sizeof(double)*3);
  	}


	for(i=0;i<Nx;i++)
	{
		Aq[i]=12.0*dx_sq/ds0;
		Bq[i]=6.0*dx_sq*w[i];   // Nm^(2/3) //
		//Bq[i]=6.0*dx_sq*Nm_02*w[i];   // wrong !!!!!! //
	}


	is=0;
	for(i=0;i<Nx;i++)  // q(x,0) //
    { 
        g[i][is]=1.0;  // q0;
    }

    for(is=1;is<=ns;is++)
    {

        for(i=0;i<Nx;i++)
        {
        	if(i==0)
            {
            	/*
                Mij[i][0]=0.0;
                Mij[i][1]=Aq[i]/3.0+Bq[i]+2.0;
                Mij[i][2]=-2.0;
                */

                Mij[i][0]=0.0;
                Mij[i][1]=-1.0;
                Mij[i][2]=1.0;

            }
            else if(i==Nx-1)
            {
            	/*
            	Mij[i][0]=-2.0;
                Mij[i][1]=Aq[i]+Bq[i]+2.0;
                Mij[i][2]=0.0;
                */
                
                
                Mij[i][0]=0.0;
                Mij[i][1]=1.0;
                Mij[i][2]=0.0;
                
                
                /*
                Mij[i][0]=-1.0;
                Mij[i][1]=1.0;
                Mij[i][2]=0.0;
                */
                
            }
            else
            {

            	Mij[i][0]=-1.0;
                Mij[i][1]=Aq[i]+Bq[i]+2.0;
                Mij[i][2]=-1.0;

            	/*
                Mij[i][0]=-dx_rx_minus[i];
                Mij[i][1]=Aq[i]+Bq[i]+2.0;
                Mij[i][2]=-dx_rx_plus[i];
                */
                
            }
        }

        for(i=0;i<Nx;i++)
        {
            if(i==0)
            {
            	func_in[i]=0.0;
            	/*
                func_in[i]=(Aq[i]/3.0-Bq[i]-2.0)*g[i][is-1]+
                			2.0*g[i+1][is-1];
                			*/
                									
            }
            else if(i==Nx-1)
            {
                func_in[i]=0.0;

                //func_in[i]=2.0*g[i-1][is-1]+(Aq[i]-Bq[i]-2.0)*g[i][is-1];
            }
            else
            {

            	func_in[i]=g[i-1][is-1]+
                			(Aq[i]-Bq[i]-2.0)*g[i][is-1]+
                			g[i+1][is-1];

            	/*
                func_in[i]=dx_rx_minus[i]*g[i-1][is-1]+
                			(Aq[i]-Bq[i]-2.0)*g[i][is-1]+
                			dx_rx_plus[i]*g[i+1][is-1];
                */
			
            }
        }

    	solve_eq_tridiag(Nx,func_in,func_out,Mij);

    	for(i=0;i<Nx;i++)
    	{
    		g[i][is]=func_out[i];
    	}

    }


	free(Aq);
	free(Bq);

	free(func_in);
	free(func_out);

	for(i=0;i<Nx;i++)
	{
		free(Mij[i]);
	}
	free(Mij);

}




void sovDif_CR_brush(double **g,double *w,int ns,int sign)
{
    int i,j,k,is;
	double *Aq,*Bq;
	double *func_in,*func_out,**Mij;
	int ZDIMM;

	Aq=(double *)malloc(sizeof(double)*Nx);
	Bq=(double *)malloc(sizeof(double)*Nx);
	func_in=(double *)malloc(sizeof(double)*Nx);
	func_out=(double *)malloc(sizeof(double)*Nx);

	Mij=(double **)malloc(sizeof(double)*Nx);
  	for(i=0;i<Nx;i++)
  	{
    	Mij[i]=(double *)malloc(sizeof(double)*3);
  	}


	for(i=0;i<Nx;i++)
	{
		Aq[i]=12.0*dx_sq/ds0;
		Bq[i]=6.0*dx_sq*w[i];
	}


	if(sign==1)
	{
		is=0;
		for(i=0;i<Nx;i++)  // q(x,0) //
    	{
    		//g[i][is]=1.0;
    		
    		if(i==j_grafting_site)
    		{
    			g[i][is]=1.0/dx;   // grafting site //
    		}
        	else
        	{
        		g[i][is]=0.0;
        	}
        	
    	}

    	for(is=1;is<=ns;is++)
    	{
        	for(i=0;i<Nx;i++)
        	{
        		if(i==0)
            	{
                	Mij[i][0]=0.0;
                	Mij[i][1]=1.0;  // depletion layer //
                	Mij[i][2]=0.0;
            	}
            	else if(i==Nx-1)
            	{
                	Mij[i][0]=0.0;
                	Mij[i][1]=1.0;
                	Mij[i][2]=0.0;
            	}
            	else
            	{
            		Mij[i][0]=-1.0;
                	Mij[i][1]=Aq[i]+Bq[i]+2.0;
                	Mij[i][2]=-1.0;
            	}
        	}

        	for(i=0;i<Nx;i++)
        	{
            	if(i==0)
            	{
            		func_in[i]=0.0;
								
	            }
            	else if(i==Nx-1)
            	{
                	func_in[i]=0.0;
            	}
           	 	else
            	{
            		func_in[i]=g[i-1][is-1]+
                				(Aq[i]-Bq[i]-2.0)*g[i][is-1]+
                				g[i+1][is-1];
            	}
        	}

    		solve_eq_tridiag_2nd(Nx,func_in,func_out,Mij);

    		for(i=0;i<Nx;i++)
    		{
    			g[i][is]=func_out[i];
    		}
    	}
	}


	if(sign==-1)
	{
		is=Ns0;
		for(i=0;i<Nx;i++)  // q(x,0) //
    	{
    		if(i==0)
    		{
    			g[i][is]=0.0;  // depletion layer //
    		}
        	else
        	{
        		g[i][is]=1.0;
        	}
    	}

    	for(is=Ns0-1;is>=0;is--)
    	{
        	for(i=0;i<Nx;i++)
        	{
        		if(i==0)
            	{
                	Mij[i][0]=0.0;
                	Mij[i][1]=1.0;  // depletion layer //
                	Mij[i][2]=0.0;
            	}
            	else if(i==Nx-1)
            	{
                	Mij[i][0]=0.0;
                	Mij[i][1]=1.0;
                	Mij[i][2]=0.0;
            	}
            	else
            	{
            		Mij[i][0]=-1.0;
                	Mij[i][1]=Aq[i]+Bq[i]+2.0;
                	Mij[i][2]=-1.0;
            	}
        	}

        	for(i=0;i<Nx;i++)
        	{
            	if(i==0)
            	{
            		func_in[i]=0.0;
								
	            }
            	else if(i==Nx-1)
            	{
                	func_in[i]=0.0;
            	}
           	 	else
            	{
            		func_in[i]=g[i-1][is+1]+
                				(Aq[i]-Bq[i]-2.0)*g[i][is+1]+
                				g[i+1][is+1];
            	}
        	}

    		solve_eq_tridiag_2nd(Nx,func_in,func_out,Mij);

    		for(i=0;i<Nx;i++)
    		{
    			g[i][is]=func_out[i];
    		}
    	}
	}


	free(Aq);
	free(Bq);

	free(func_in);
	free(func_out);

	for(i=0;i<Nx;i++)
	{
		free(Mij[i]);
	}
	free(Mij);

}



void solve_PB(double *phA, double *eta)
{
    int i;
    int i1,i2;
    int iter_PB;

    double err_max,err_check;

    double *pot_elec_old;

    double *V_in,*V_out,**Aij;
    double *dxeps_4;

    double correl;



    ///// Green's function //////
   	int iG,j,k;
   	double *G_A,*G_B,G_C,G_D;
   	//double G_diff_k_sum;
   	double wk,delk;


   	//double G_diff_k_sum_exact;
    ////////////////////////////




    pot_elec_old=(double *)malloc(sizeof(double)*Nx);

    dxeps_4 = (double *)malloc(sizeof(double)*Nx);


    V_in=(double *)malloc(sizeof(double)*Nx);
    V_out=(double *)malloc(sizeof(double)*Nx);

    Aij = (double **)malloc(sizeof(double)*Nx);
    for(i=0;i<Nx;i++)
    {
    	Aij[i] = (double *)malloc(sizeof(double)*3);
    }

    //G_A=(double *)malloc(sizeof(double)*Nx_G);
   	//G_B=(double *)malloc(sizeof(double)*Nx_G);




   	
    ////// check ///////

    if(SelfEnergy_type==0)
    {
    	for(i=0;i<Nx;i++)
    	{
        	rho_elec_plus[i]=c0_plus;rho_elec_minus[i]=c0_minus; // check //
        	pot_elec[i]=0.0;
    	}
    }
    
    ////////////////////
    



    iter_PB=0;

	do
	{
        iter_PB=iter_PB+1;


        //************************** self energy **************************
		if(SelfEnergy_type==1)
        {

        	////////////// point charge with WKB //////////////
        	/*
        	for(i=1;i<Nx;i++)
        	{

        		kappa_sq[i]=(Z_plus*Z_plus*rho_elec_plus[i]+Z_minus*Z_minus*rho_elec_minus[i])/eps_prof[i];
        		kappa[i]=sqrt(kappa_sq[i]);

        		correl=-kappa[i]+0.5*Delta_image*exp(-2.0*kappa[i]*rx[i])/rx[i];

	    		u_plus[i]=correl*Z_plus*Z_plus/eps_r_prof[i]*28.47;
	    		u_minus[i]=correl*Z_minus*Z_minus/eps_r_prof[i]*28.47;
        	}
        	u_plus[0]=u_plus[1];
        	u_minus[0]=u_minus[1];
        	*/
        	////////////// point charge with WKB over //////////////


        	
        	for(i=0;i<Nx;i++)
        	{
        		kappa_sq[i]=(Z_plus*Z_plus*rho_elec_plus[i]+Z_minus*Z_minus*rho_elec_minus[i])/eps_prof[i];
        		kappa[i]=sqrt(kappa_sq[i]);
        	}


        	//////////////////////////// short term self energy ////////////////////////////
        	for(i=1;i<Nx;i++)
        	{
        		//printf("i=%d,c+=%10.3e,c-=%10.3e,eps=%10.3e,kappa=%10.3e\n",i,rho_elec_plus[i],rho_elec_minus[i],eps_prof[i],kappa[i]); exit(0);

	    		a_kap_Pi=a_plus*kappa[i]/Pi_sqrt;
	    		i_Erf=(int)(a_kap_Pi/dx_Erf);

	    		u_plus_S[i]=0.0; //1.0/a_plus;   // Born term //
	    		u_plus_S[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    		u_plus_S[i]*=Z_plus*Z_plus/eps_r_prof[i]*28.47;


	    		a_kap_Pi=a_minus*kappa[i]/Pi_sqrt;
	    		i_Erf=(int)(a_kap_Pi/dx_Erf);

	    		u_minus_S[i]=0.0; //1.0/a_minus;   // Born term //
	    		u_minus_S[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    		u_minus_S[i]*=Z_minus*Z_minus/eps_r_prof[i]*28.47;

        	}

        	u_plus_S[0]=u_plus_S[1];
        	u_minus_S[0]=u_minus_S[1];
        	///////////////////////// short term self energy over //////////////////////////
        	


          if(SelfEnergy_long==1)
          {

        	//////////////////////////// long term selfenergy (Green's function) ////////////////////////////
        	for(i=1;i<Nx-1;i++) // cut off two ends //
        	{
        		
        		G_diff_k_sum=0.0;


        		if(i>0)
        		//if(i==Nx-2)
        		{
        			//////////////////// G(k,z,z') ////////////////
        			G_A=(double *)malloc(sizeof(double)*Nx_G);
   					G_B=(double *)malloc(sizeof(double)*Nx_G);

        			for(k=0;k<G_Nk;k++)
        			//for(k=40;k<41;k++)
        			{

        				gk=G_k[k];
        				gk_sq=gk*gk;

        				for(iG=0;iG<Nx;iG++)
        				{
        					G_A[iG]=-2.0-dx_sq*(kappa_sq[iG]+gk_sq);
        					G_B[iG]=-gk*dx/eps_prof[iG];  // -dx_sq/dx/eps_prof[i];
        				}
        				for(iG=Nx;iG<Nx_G;iG++)
        				{
        					G_A[iG]=G_A[Nx-1];
        					G_B[iG]=G_B[Nx-1];
        				}

        				G_C=-(1.0+gk*dx*eps_ratio_WS);

        				wk=sqrt(kappa_sq[Nx-1]+gk_sq);
        				delk=(eps_r_S*wk-eps_r_W*gk)/(eps_r_S*wk+eps_r_W*gk);  //printf("gk=%10.3e,wk=%10.3e,delk=%10.3e\n",gk,wk,delk);
        				//G_D=0.0; //gk*0.5/wk/eps_S*(exp(wk*(rx_G[i]-rx_G[Nx-1]))+delk*exp(-wk*(rx_G[Nx-1]+rx_G[i])));
        				G_D=-(1.0-wk*dx);

        				//printf("gk=%10.3e,G_D=%10.4e\n",gk,G_D);

        				solve_Green(Nx_G,G_A,G_B,G_C,G_D,i);

        				G_diff_k[k]=G_out; //*G_k[k];

        				//G_diff_k_exact[k]=gk*0.5/wk/eps_S*(1.0+delk*exp(-2.0*wk*rx_G[i]));  // check //
        			}
        			free(G_A);
					free(G_B);
        			////////////////////////////////////////////////
        			//exit(0);




        			//////////////////// G0(k,z,z') ////////////////
        			G_A=(double *)malloc(sizeof(double)*Nx_G);
   					G_B=(double *)malloc(sizeof(double)*Nx_G);

        			for(k=0;k<G_Nk;k++)
        			{

        				///////// free space Green's function for point charge ///////////
        				/*
        				gk=G_k[k];
        				gk_sq=gk*gk;
	
        				for(iG=0;iG<Nx;iG++)
        				{
        					G_A[iG]=-2.0-dx_sq*gk_sq;
        					G_B[iG]=-gk*dx/eps_prof[iG];  // -dx_sq/dx/eps_prof[i];
        				}
        				for(iG=Nx;iG<Nx_G;iG++)
        				{
        					G_A[iG]=G_A[Nx-1];
        					G_B[iG]=G_B[Nx-1];
        				}

        				G_C=0.5/eps_S*exp(gk*(rx_G[0]-rx_G[i]));
        				
        				G_D=0.5/eps_S*exp(gk*(rx_G[i]-rx_G[Nx_G-1]));

        				solve_Green_0(Nx_G,G_A,G_B,G_C,G_D,i);
						*/
        				/////////////////////////////////////////////////



        				gk=G_k[k];
        				gk_sq=gk*gk;
	
        				for(iG=0;iG<Nx;iG++)
        				{
        					G_A[iG]=-2.0-dx_sq*(kappa_sq[i]+gk_sq);  // with local kappa //
        					G_B[iG]=-gk*dx/eps_prof[iG];
        				}
        				for(iG=Nx;iG<Nx_G;iG++)
        				{
        					G_A[iG]=G_A[Nx-1];
        					G_B[iG]=G_B[Nx-1];
        				}

        				wk=sqrt(kappa_sq[Nx-1]+gk_sq);
        				G_C=-(1.0+wk*dx);
        				G_D=-(1.0-wk*dx);

        				solve_Green(Nx_G,G_A,G_B,G_C,G_D,i);


        				G_diff_k[k]-=G_out;


        			}
        			free(G_A);
					free(G_B);
        			////////////////////////////////////////////////



        			Simpson_integral(G_Nk,G_dk,G_diff_k);  //printf("G_diff_k_sum=%10.3e\n",G_diff_k_sum); exit(0);

        			u_plus_L[i]=(0.25*Z_plus*Z_plus/Pi)*G_diff_k_sum;
        			u_minus_L[i]=(0.25*Z_minus*Z_minus/Pi)*G_diff_k_sum;


        		}

        	}

        	u_plus_L[0]=u_plus_L[1];
        	u_minus_L[0]=u_minus_L[1];

        	u_plus_L[Nx-1]=u_plus_L[Nx-2];
        	u_minus_L[Nx-1]=u_minus_L[Nx-2];
        	///////////////////////// long term selfenergy (Green's function) over //////////////////////////
			
		  }



        	for(i=0;i<Nx;i++)
        	{
        		u_plus[i]=u_plus_S[i]+u_plus_L[i];
        		u_minus[i]=u_minus_S[i]+u_minus_L[i];
	    	}


	    	
	    	/*
			FILE *fp=fopen("selfenergy_check.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],1.0-phA[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);
			

			fp=fopen("selfenergy_S_and_L.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[i],u_plus_L[i]);
			}
			fclose(fp);
			exit(0);
			*/



        }
        else if(SelfEnergy_type==0)
        {
        	for(i=0;i<Nx;i++)
        	{
        		u_plus[i]=0.0;
        		u_minus[i]=0.0;
        	}
        }
        //************************** self energy over **************************





        for(i=0;i<Nx;i++)
        {
        	pot_elec_old[i]=pot_elec[i];
        }

		for(i=0;i<Nx;i++)
		{
			rho_elec_plus[i]=fugac_plus*exp(-Z_plus*pot_elec[i]-u_plus[i]-v_plus_ratio*eta[i]);

			rho_elec_minus[i]=fugac_minus*exp(Z_minus*pot_elec[i]-u_minus[i]-v_minus_ratio*eta[i]);

			rho_elec_polym[i]=fc/v0*phA[i];

			rho_elec[i]=Z_plus*rho_elec_plus[i]-Z_minus*rho_elec_minus[i]-rho_elec_polym[i];
		}



		Aij[0][1]=-1.0;Aij[0][2]=1.0;

    	for(i=1;i<Nx-1;i++)
    	{
    		dxeps_4[i]=0.25*(eps_prof[i+1]-eps_prof[i-1])/eps_prof[i];

    		Aij[i][0]=1.0-dxeps_4[i];
   			Aij[i][1]=-2.0;
    		Aij[i][2]=1.0+dxeps_4[i];

    		/*
    		Aij[i][0]=dx_rx_minus[i]-dxeps_4[i];
   			Aij[i][1]=-2.0;
    		Aij[i][2]=dx_rx_plus[i]+dxeps_4[i];
    		*/
    	}
   		Aij[Nx-1][1]=1.0;




   		//V_in[0]=0.0;
   		V_in[0]=-Chg_surf/eps_S*dx;
    	for(i=1;i<Nx-1;i++)
    	{
    		V_in[i]=-dx_sq*rho_elec[i]/eps_prof[i];
    	}
    	V_in[Nx-1]=0.0;

		solve_eq_tridiag(Nx,V_in,V_out,Aij);

		for(i=0;i<Nx;i++)
		{
    		pot_elec[i]=wopt_PB*V_out[i]+(1.0-wopt_PB)*pot_elec_old[i];
   		}

		err_max=0.0;
		for(i=0;i<Nx;i++)
		{
			err_check=pow((pot_elec[i]-pot_elec_old[i]),2);
			if(err_check>err_max)err_max=err_check;
		}
		err_max=sqrt(err_max);




				if(SelfEnergy_type==0||SelfEnergy_long==0)
				{
					if(iter_PB%50==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}
				else
				{
					if(iter_PB%1==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}




				/////////////////////// trace PB iteration /////////////////////////
				/*
				if(SelfEnergy_type==0||SelfEnergy_long==0)
				{
					if(iter_PB%100==0)
					{
						FILE *fp=fopen("PB_iteration.dat","w");

						//fprintf(fp,"iter_PB=%d\n",iter_PB);
						//fprintf(fp,"\n");
						for(i=0;i<Nx;i++)
						{
							phA[i]=0.0;

							fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
							rx[i],phA[i],1.0-phA[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);
						}
						fclose(fp);

						fp=fopen("selfenergy_S_and_L.dat","w");
						for(i=0;i<Nx;i++)
						{
							fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[i],u_plus_L[i]);
						}
						fclose(fp);
					}
				}
				else
				{
					if(iter_PB%10==0)
					{
						FILE *fp=fopen("PB_iteration.dat","w");

						//fprintf(fp,"iter_PB=%d\n",iter_PB);
						//fprintf(fp,"\n");
						for(i=0;i<Nx;i++)
						{
							phA[i]=0.0;

							fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
							rx[i],phA[i],1.0-phA[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);
						}
						fclose(fp);

						fp=fopen("selfenergy_S_and_L.dat","w");
						for(i=0;i<Nx;i++)
						{
							fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[i],u_plus_L[i]);
						}
						fclose(fp);
					}
				}
				*/
				/////////////////////// trace PBiteration /////////////////////////




	}while(err_max>Sm_PB&&iter_PB<MaxIT_PB);

	//if(iter%20==0)printf("iter=%d,err_max_PB=%10.5e,iter_PB=%d\n",iter,err_max,iter_PB);  // check //

	err_PB=err_max;



	///// get electric field /////
	for(i=0;i<Nx;i++)
	{
		if((i>0)&&(i<Nx-1))
		{
			i1=i-1;
			i2=i+1;
			field_elec[i][0]=0.5*(pot_elec[i1]-pot_elec[i2])/dx;
		}
	}

	i=0;i=i;i2=i+1;
	field_elec[i][0]=field_elec[i2][0];

	i=Nx-1;i=i;i2=i-1;
	field_elec[i][0]=field_elec[i2][0];


	for(i=0;i<Nx;i++) 
	{


		field_elec_sq[i]=field_elec[i][0]*field_elec[i][0];
						  //+field_elec[i][1]*field_elec[i][1];

	}


	free(pot_elec_old);

	free(dxeps_4);


	free(V_out);
    free(V_in);
    for(i=0;i<Nx;i++)
	{
		free(Aij[i]);
	}
	free(Aij);

	//free(G_A);
	//free(G_B);


}




void solve_PB_linearized(double *phA, double *eta)
{
    int i, j, k;
    int i1,i2;
    int iter_PB;

    double err_max,err_check;

    double *pot_elec_old;

    double *V_in,*V_out,**Aij;
    double *dxeps_4;

    pot_elec_old=(double *)malloc(sizeof(double)*Nx);

    dxeps_4 = (double *)malloc(sizeof(double)*Nx);


    V_in=(double *)malloc(sizeof(double)*Nx);
    V_out=(double *)malloc(sizeof(double)*Nx);

    Aij = (double **)malloc(sizeof(double)*Nx);
    for(i=0;i<Nx;i++)
    {
    	Aij[i] = (double *)malloc(sizeof(double)*3);
    }


    iter_PB=0;

	do
	{
        iter_PB=iter_PB+1;


      //if(err_max<1e-5)
      //{

        //************************** self energy **************************
		if(SelfEnergy_type==1)
        {

        	for(i=0;i<Nx;i++)
        	{
        		kappa[i]=sqrt((Z_plus*Z_plus*rho_elec_plus[i]+Z_minus*Z_minus*rho_elec_minus[i])/eps_prof[i]);

        		//printf("i=%d,c+=%10.3e,c-=%10.3e,eps=%10.3e,kappa=%10.3e\n",i,rho_elec_plus[i],rho_elec_minus[i],eps_prof[i],kappa[i]); exit(0);


	    		a_kap_Pi=a_plus*kappa[i]/Pi_sqrt;
	    		i_Erf=(int)(a_kap_Pi/dx_Erf);

	    		u_plus[i]=0.0; //1.0/a_plus;   // Born term //
	    		u_plus[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    		u_plus[i]*=Z_plus*Z_plus/eps_r_prof[i]*28.47;


	    		a_kap_Pi=a_minus*kappa[i]/Pi_sqrt;
	    		i_Erf=(int)(a_kap_Pi/dx_Erf);

	    		u_minus[i]=0.0; //1.0/a_minus;   // Born term //
	    		u_minus[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    		u_minus[i]*=Z_minus*Z_minus/eps_r_prof[i]*28.47;
	    	}

        }
        else if(SelfEnergy_type==0)
        {
        	for(i=0;i<Nx;i++)
        	{
        		u_plus[i]=0.0;
        		u_minus[i]=0.0;
        	}
        }

        
        /*	
        	FILE *fp=fopen("selfenergy_check.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],1.0-phA[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);
			//exit(0);
		*/
        //************************** self energy over **************************

      //}


        for(i=0;i<Nx;i++)
        {
        	pot_elec_old[i]=pot_elec[i];
        }

		for(i=0;i<Nx;i++)
		{
			rho_elec_plus[i]=fugac_plus*exp(-Z_plus*pot_elec[i]-u_plus[i]-v_plus_ratio*eta[i]);

			rho_elec_minus[i]=fugac_minus*exp(Z_minus*pot_elec[i]-u_minus[i]-v_minus_ratio*eta[i]);

			rho_elec_polym[i]=fc/v0*phA[i];

			rho_elec[i]=Z_plus*rho_elec_plus[i]-Z_minus*rho_elec_minus[i]-rho_elec_polym[i];

		}

			/*
			FILE *fp=fopen("selfenergy_check.dat","w");
			for(i=0;i<Nx;i++)
			{
				fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
					rx[i],phA[i],1.0-phA[i],pot_elec[i],rho_elec_plus[i]/c0_scale,rho_elec_minus[i]/c0_scale,rho_elec[i]/c0_scale,u_plus[i],u_minus[i]);

			}
			fclose(fp);
			exit(0);
			*/



		Aij[0][1]=1.0;Aij[0][2]=-1.0;
    	for(i=1;i<Nx-1;i++)
    	{
    		dxeps_4[i]=0.25*(eps_prof[i+1]-eps_prof[i-1])/eps_prof[i];

    		Aij[i][0]=1.0-dxeps_4[i];
   			//Aij[i][1]=-2.0;
   			Aij[i][1]=-(2.0+dx_sq/eps_prof[i]*(Z_plus*Z_plus*rho_elec_plus[i]+Z_minus*Z_minus*rho_elec_minus[i]));
    		Aij[i][2]=1.0+dxeps_4[i];

    	}
   		Aij[Nx-1][1]=1.0;

   		V_in[0]=0.0;
    	for(i=1;i<Nx-1;i++)
    	{
    		//V_in[i]=-dx_sq*rho_elec[i]/eps_prof[i];
    		V_in[i]=-dx_sq/eps_prof[i]*(rho_elec[i]+Z_plus*rho_elec_plus[i]*(1.0+Z_plus*pot_elec_old[i])-Z_minus*rho_elec_minus[i]*(1.0-Z_minus*pot_elec_old[i]));
    	}
    	V_in[Nx-1]=0.0;

		solve_eq_tridiag(Nx,V_in,V_out,Aij);

		for(i=0;i<Nx;i++)
		{
    		pot_elec[i]=wopt_PB*V_out[i]+(1.0-wopt_PB)*pot_elec_old[i];
   		}

		err_max=0.0;
		for(i=0;i<Nx;i++)
		{
			err_check=pow((pot_elec[i]-pot_elec_old[i]),2);
			if(err_check>err_max)err_max=err_check;
		}
		err_max=sqrt(err_max);


					/*
					if(iter_PB%100==0)
					{
						//printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
						printf("iter_PB_linearized=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
					*/



	}while(err_max>Sm_PB&&iter_PB<MaxIT_PB);

	if(iter%20==0)printf("iter=%d,err_max_PB=%10.5e,iter_PB=%d\n",iter,err_max,iter_PB);  // check //

	err_PB=err_max;



	///// get electric field /////
	for(i=0;i<Nx;i++)
	{
		if((i>0)&&(i<Nx-1))
		{
			i1=i-1;
			i2=i+1;
			field_elec[i][0]=0.5*(pot_elec[i1]-pot_elec[i2])/dx;
		}
	}

	i=0;i=i;i2=i+1;
	field_elec[i][0]=field_elec[i2][0];

	i=Nx-1;i=i;i2=i-1;
	field_elec[i][0]=field_elec[i2][0];


	for(i=0;i<Nx;i++) 
	{


		field_elec_sq[i]=field_elec[i][0]*field_elec[i][0];
						  //+field_elec[i][1]*field_elec[i][1];

	}


	free(pot_elec_old);

	free(dxeps_4);


	free(V_out);
    free(V_in);
    for(i=0;i<Nx;i++)
	{
		free(Aij[i]);
	}
	free(Aij);

}



void solve_eq_tridiag(int n,double *in,double *out,double **aij)   //  Reflection BC at 0; natural BC at infinity //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    for(i=n-2;i>=0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

    //printf("in[n-1]=%10.4e\n",in[n-1]);exit(0);

}






void solve_eq_tridiag_1st(int n,double *in,double *out,double **aij)   //  Reflection BC at both ends //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	//for(i=1;i<n-1;i++)
   	for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    //for(i=1;i<n-1;i++)
   	for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    for(i=n-2;i>=0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

    //printf("in[n-1]=%10.4e\n",in[n-1]);exit(0);

}



void solve_eq_tridiag_2nd(int n,double *in,double *out,double **aij)   //  Natural BC at both ends //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    //for(i=n-2;i>=0;i--)
    for(i=n-2;i>0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

}



void function_Erf()
{
	int i;
	double sum;


	sum=0.0;
	for(i=0;i<N_Erf;i++)
	{
		x_Erf[i]=i*dx_Erf;
		sum+=2.0/Pi_sqrt*exp(-x_Erf[i]*x_Erf[i])*dx_Erf;
		y_Erf[i]=sum;
		y_Erfc[i]=1-sum;
	}

}



void find_H_brush(double *phA)
{
	int i;
	double phA_cutoff;


	phA_cutoff=1e-4;


	for(i=Nx-1;i>0;i--)
	{
		if(phA[i]>phA_cutoff)
		{
			H_brush=rx[i]+(phA_cutoff-phA[i])/(phA[i+1]-phA[i])*dx;
			return;
		}
	}

}



void solve_Green(int n,double *gA,double *gB,double gC,double gD,int gj)
{
   	int i;
	double *func_in,*func_out,**Mij;

	double wk,delk,g_exact;


	func_in=(double *)malloc(sizeof(double)*n);
	func_out=(double *)malloc(sizeof(double)*n);

	Mij=(double **)malloc(sizeof(double)*n);
  	for(i=0;i<n;i++)
  	{
    	Mij[i]=(double *)malloc(sizeof(double)*3);
  	}


  	G_out=0.0; //clear //

  	for(i=0;i<n;i++)
    {
    	if(i==gj)
    	{
    		func_in[i]=gB[i];
    	}
    	/*
    	else if (i==n-1)
    	{
    		func_in[i]=gD;
    	}
    	*/
    	else
    	{
    		func_in[i]=0.0;
    	}
    }

  	for(i=0;i<n;i++)
    {
        if(i==0)
        {
            Mij[i][0]=0.0;
            Mij[i][1]=gC;
            Mij[i][2]=1.0;
       	}
        else if(i==n-1)
       	{
       		//Mij[i][0]=0.0;
            Mij[i][0]=gD;
            Mij[i][1]=1.0;
            Mij[i][2]=0.0;
        }
        else
        {
            Mij[i][0]=1.0;
            Mij[i][1]=gA[i];
            Mij[i][2]=1.0;
        }
    }


    //solve_eq_tridiag(n,func_in,func_out,Mij);
    solve_eq_tridiag_1st(n,func_in,func_out,Mij);

  	G_out=func_out[gj];
  	//printf("G_out=%10.4e\n",G_out); //exit(0);  // check //



  	////// check G(k,z,z') //////
  	/*
  	wk=sqrt(kappa_sq[gj]+gk_sq); delk=(eps_r_S*wk-eps_r_W*gk)/(eps_r_S*wk+eps_r_W*gk); // k=0 //
  	printf("gk=%10.3e,wk=%10.3e,delk=%10.3e\n",gk,wk,delk);

  	FILE *fp=fopen("Greenfunction_check.dat","w");
  	for(i=0;i<n;i++)
    {
    	if(i<=gj)
    	{
    		g_exact=0.5/wk/eps_S*(exp(wk*(rx_G[i]-rx_G[gj]))+delk*exp(-wk*(rx_G[i]+rx_G[gj])));
    	}
    	else
    	{
    		g_exact=0.5/wk/eps_S*(exp(wk*(rx_G[gj]-rx_G[i]))+delk*exp(-wk*(rx_G[i]+rx_G[gj])));
    	}
    	//if(i==n-1)printf("g_exact=%10.4e\n",g_exact);
		fprintf(fp,"%10.3e %10.5e %10.5e\n",rx_G[i],gk*g_exact,func_out[i]);
	}
	fclose(fp);
	exit(0);
	*/
  	///////////////////



  	////// check G0(k,z,z') //////
  	/*
  	wk=gk; delk=(eps_r_S-eps_r_W)/(eps_r_S+eps_r_W); // k=0 //
  	printf("gk=%10.3e,wk=%10.3e,delk=%10.3e\n",gk,wk,delk);

  	FILE *fp=fopen("Greenfunction_check.dat","w");
  	for(i=0;i<n;i++)
    {
    	if(i<=gj)
    	{
    		//g_exact=0.5/eps_S*(exp(wk*(rx_G[i]-rx_G[gj]))+delk*exp(-wk*(rx_G[i]+rx_G[gj])));
    		g_exact=0.5/eps_S*(exp(wk*(rx_G[i]-rx_G[gj])));
    	}
    	else
    	{
    		//g_exact=0.5/eps_S*(exp(wk*(rx_G[gj]-rx_G[i]))+delk*exp(-wk*(rx_G[i]+rx_G[gj])));
    		g_exact=0.5/eps_S*(exp(wk*(rx_G[gj]-rx_G[i])));
    	}
    	//if(i==n-1)printf("g_exact=%10.4e\n",g_exact);
		fprintf(fp,"%10.3e %10.5e %10.5e\n",rx_G[i],g_exact,func_out[i]);
	}
	fclose(fp);
	exit(0);
	*/
  	///////////////////



	free(func_in);
	free(func_out);

	for(i=0;i<n;i++)
	{
		free(Mij[i]);
	}
	free(Mij);

}




void solve_Green_0(int n,double *gA,double *gB,double gC,double gD,int gj)
{
   	int i;
	double *func_in,*func_out,**Mij;

	double wk,delk,g_exact;


	func_in=(double *)malloc(sizeof(double)*n);
	func_out=(double *)malloc(sizeof(double)*n);

	Mij=(double **)malloc(sizeof(double)*n);
  	for(i=0;i<n;i++)
  	{
    	Mij[i]=(double *)malloc(sizeof(double)*3);
  	}



  	G_out=0.0; //clear //

  	for(i=0;i<n;i++)
    {
    	if(i==gj)
    	{
    		func_in[i]=gB[i];
    	}
    	else if (i==0)
    	{
    		func_in[i]=gC;
    	}
    	else if (i==n-1)
    	{
    		func_in[i]=gD;
    	}
    	else
    	{
    		func_in[i]=0.0;
    	}
    }


  	for(i=0;i<n;i++)
    {
        if(i==0)
        {
            Mij[i][0]=0.0;
            Mij[i][1]=1.0;
            Mij[i][2]=0.0;
       	}
        else if(i==n-1)
       	{
            Mij[i][0]=0.0;
            Mij[i][1]=1.0;
            Mij[i][2]=0.0;
        }
        else
        {
            Mij[i][0]=1.0;
            Mij[i][1]=gA[i];
            Mij[i][2]=1.0;
        }
    }

    solve_eq_tridiag_2nd(n,func_in,func_out,Mij);

  	G_out=func_out[gj];
  	//printf("G_out=%10.4e\n",G_out); //exit(0);  // check //



  	////// check G0(k,z,z') //////
  	/*
  	wk=gk; delk=(eps_r_S-eps_r_W)/(eps_r_S+eps_r_W); // k=0 //
  	printf("gk=%10.3e,wk=%10.3e,delk=%10.3e\n",gk,wk,delk);

  	FILE *fp=fopen("Greenfunction_check.dat","w");
  	for(i=0;i<n;i++)
    {
    	if(i<=gj)
    	{
    		g_exact=0.5/eps_S*(exp(wk*(rx_G[i]-rx_G[gj])));
    	}
    	else
    	{
    		g_exact=0.5/eps_S*(exp(wk*(rx_G[gj]-rx_G[i])));
    	}
    	//if(i==n-1)printf("g_exact=%10.4e\n",g_exact);
		fprintf(fp,"%10.3e %10.5e %10.5e\n",rx_G[i],g_exact,func_out[i]);
	}
	fclose(fp);
	exit(0);
	*/
  	///////////////////



	free(func_in);
	free(func_out);

	for(i=0;i<n;i++)
	{
		free(Mij[i]);
	}
	free(Mij);

}




void Simpson_integral(int n,double *h_simp,double *y_simp)
{
	int i,j;
	int n_half;
	double A,B,C,D;
	double yA,yB,yC;
	double out;


	n_half=n/2;

	out=0.0;

	for(j=0;j<n_half-1;j++)
	{
		i=2*j;

		A=2.0-h_simp[i+1]/h_simp[i];
		B=pow((h_simp[i]+h_simp[i+1]),2.0)/(h_simp[i]*h_simp[i+1]);
		C=2.0-h_simp[i]/h_simp[i+1];
		D=1.0/6*(h_simp[i]+h_simp[i+1]);

		yA=y_simp[i];
		yB=y_simp[i+1];
		yC=y_simp[i+2];

		out+=D*(A*yA+B*yB+C*yC);

		//printf("j=%d,out=%10.3e\n",j,out);
	}
	//exit(0);

	G_diff_k_sum=out;

}