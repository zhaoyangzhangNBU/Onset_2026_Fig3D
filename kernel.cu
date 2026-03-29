// Created by Zhaoyang Zhang 02/25/2020
// Copyright 2020 Zhaoyang Zhang. All rights reserved.

// LR1 model for Control
// Adding I_to in LRd_94 model 

// Paras Set in LRd_91 model
#define         C_m         		1.0
#define         E_Na        		54.40
#define         E_K         		-77.0
#define         E_K1        		-87.260163
#define         G_Kp        		0.0183
#define         E_Kp        		-87.260163
#define         G_b         		0.03921
#define         E_b         		-59.87

#ifndef 		d_shift				//d
#define         d_shift				0.0
#endif	

#ifndef 		f_shift				//f
#define         f_shift				0.0
#endif	

#ifndef 		taud_alpha			//tau_d
#define         taud_alpha  		0.150
#endif	

#ifndef 		tauf_beta			//tau_f
#define         tauf_beta   		1.0
#endif	

#ifndef 		taux_gama			//tau_x
#define         taux_gama   		1.0
#endif	

#define         tauh_b  			1.0
//Para Set

#define    		pos(var_th,x,y) 	((Length)*NDIM*(y)+NDIM*(x)+var_th)
/* Aliases of state variables. */
#define 		V       			state_var[pos(0,idx,idy)]
#define 		m         			state_var[pos(1,idx,idy)]
#define 		h        			state_var[pos(2,idx,idy)]
#define 		j         			state_var[pos(3,idx,idy)]
#define 		d          			state_var[pos(4,idx,idy)]
#define 		f          			state_var[pos(5,idx,idy)]
#define 		X          			state_var[pos(6,idx,idy)]
#define 		Ca          		state_var[pos(7,idx,idy)]
#define 		zdv        			state_var[pos(8,idx,idy)]		//New
#define 		ydv        			state_var[pos(9,idx,idy)]
#define 		m2        			state_var[pos(10,idx,idy)]	
#define 		h2        			state_var[pos(11,idx,idy)]	
#define 		j2       			state_var[pos(12,idx,idy)]		//New

/* -------------------------------------------------------------
 * Model currents
 */
__device__ double comp_current(double *state_var, int idx, int idy, double G_Na, double G_si, double G_to, double G_K1, double G_K, double G_tos);
__device__ double comp_current(double *state_var, int idx, int idy, double G_Na, double G_si, double G_to, double G_K1, double G_K, double G_tos)
{
			double I_ion;
			double I_Na,I_si,I_K,I_K1,I_Kp,I_b,I_tof,I_tos;
			double X_i,E_si,Kp;
			double m_inf,h_inf,j_inf,d_inf,f_inf,X_inf,K1_inf;
			double tau_m,tau_h,tau_j,tau_d,tau_f,tau_X;
			double alpha_m,alpha_h,alpha_j,alpha_d,alpha_f,alpha_X,alpha_K1;
			double beta_m,beta_h,beta_j,beta_d,beta_f,beta_X,beta_K1;
			double alpha_m2,alpha_h2,beta_m2,beta_h2;
	
			double tau_m2,tau_h2,tau_j2,m2_inf,h2_inf,j2_inf;
	
			E_si=80.0;
            //E_si=7.70-13.0287*log(Ca);  
			//!--------------Modifications to LRd91---------------
	
	        if(V>-100.0)
            {
                    X_i=2.837*(exp((0.04*(V+77.0)))-1.0)/(V+77.0)/(exp(0.04*(V+35.0)));
		            if(fabs(V+77.0)<1e-3) X_i=0.60880;
            }
	        else
            {
                    X_i=1.0;
            }
            alpha_K1=1.02/(1.0+exp(0.2385*(V-E_K1-59.215)));
	        beta_K1=((0.49124*exp(0.08032*(V-E_K1+5.476)))+(exp(0.06175*(V-E_K1-594.31))))/(1.0+exp(-0.5143*(V-E_K1+4.753)));
	        K1_inf=alpha_K1/(alpha_K1+beta_K1);
	        Kp=1.0e0/(1.0e0+(exp((7.488e0-V)/5.98e0)));
            //----------E_si, X_i, K1_inf, Kp-----------
            //-------------------------------------------------------	
			
            //I_to fast
            double v=V;
            double gitodv = 0.5;
            double rvdv = exp(v/100.0);
            double azdv = (10.0*exp((v-40.0)/25.0))/(1+exp((v-40.0)/25.0));
            double bzdv = (10.0*exp(-(v+90.0)/25.0))/(1+exp(-(v+90.0)/25.0));
            double tauzdv = 1.0/(azdv+bzdv);
            double zssdv = azdv/(azdv+bzdv);
            double aydv = 0.015/(1+exp((v+60)/5));
            double bydv = (0.1*exp((v+25)/5.0))/(1+exp((v+25.0)/5.0));
            double tauydv = 1.0/(aydv+bydv);
            double yssdv = aydv/(aydv+bydv);
			
			
            double RR=exp(V/300.0);
            I_tos=G_tos*m2*h2*j2*RR*(V-E_K);    //
			//----------------------  I_tos ------------------------------------------
			

            I_Na=G_Na*m*m*m*h*j*(V-E_Na);       				//Fast sodium current
	        I_si=G_si*d*f*(V-E_si);             				//Slow inward current
	        I_K=G_K*X*X_i*(V-E_K);              				//Time-dependent potassium current
	        I_K1=G_K1*K1_inf*(V-E_K1);          				//Time-independent potassium current
            I_Kp=G_Kp*Kp*(V-E_Kp);              				//Plateau potassium current
	        I_b=G_b*(V-E_b);                    				//Background current
            I_tof = G_to*gitodv*zdv*zdv*zdv*ydv*rvdv*(v-E_K);   //I_to
	        I_ion=I_Na+I_si+I_K+I_K1+I_Kp+I_b+I_tof+I_tos;
	        //-----------------Ions Currents-------------------------
			
	        alpha_m=0.32*(V+47.13)/(1.0-exp(-0.10*(V+47.13)));
            if ((V+47.13)*(V+47.13) < 1e-4)
            {
                    alpha_m = 0.32/0.1;
            }
	        beta_m=0.08*exp(-V/11.0);
	        if(V>-40.0)
            {
                    alpha_h=0.0;
                    beta_h=1.0/(0.13*(1.0+exp(-(V+10.66)/11.10)));
                    alpha_j=0.0;
                    beta_j=0.30*exp(-2.535e-7*V)/(1.0+exp(-0.10*(V+32.0)));
            }
            else
            {
                    alpha_h=0.135*exp(-(V+80.0)/6.80);
                    beta_h=3.56*exp(0.079*V)+3.10e5*exp(0.35*V);
                    alpha_j=(-127140.0*exp(0.2444*V)-3.474e-5*exp(-0.04391*V))*(V+37.78)/(1.0+exp(0.311*(V+79.23)));
                    beta_j=0.1212*exp(-0.01052*V)/(1.0+exp(-0.1378*(V+40.14)));
            }
            alpha_d=0.095*exp(-0.01*(V+d_shift-5.0))/(1.0+exp(-0.072*(V+d_shift-5.0)));
            beta_d=0.070*exp(-0.017*(V+d_shift+44.0))/(1.0+exp(0.05*(V+d_shift+44.0)));
            alpha_f=0.012*exp(-0.008*(V+f_shift+28.0))/(1.0+exp(0.15*(V+f_shift+28.0)));
            beta_f=0.0065*exp(-0.02*(V+f_shift+30.0))/(1.0+exp(-0.20*(V+f_shift+30.0)));
            alpha_X=0.0005*exp(0.083*(V+50.0))/(1.0+exp(0.057*(V+50.0)));
            beta_X=0.0013*exp(-0.06*(V+20.0))/(1.0+exp(-0.04*(V+20.0)));
	        m_inf=alpha_m/(alpha_m+beta_m);tau_m=1.0/(alpha_m+beta_m);
	        h_inf=alpha_h/(alpha_h+beta_h);tau_h=1.0/(alpha_h+beta_h);
	        j_inf=alpha_j/(alpha_j+beta_j);tau_j=1.0/(alpha_j+beta_j);
	        d_inf=alpha_d/(alpha_d+beta_d);tau_d=1.0/(alpha_d+beta_d);
	        f_inf=alpha_f/(alpha_f+beta_f);tau_f=1.0/(alpha_f+beta_f);
	        X_inf=alpha_X/(alpha_X+beta_X);tau_X=1.0/(alpha_X+beta_X);
			
			tau_h=tau_h*tauh_b;
	        tau_d=tau_d*taud_alpha;
	        tau_f=tau_f*tauf_beta;
	        tau_X=tau_X*taux_gama;
            //--------------Modifications to LRd91---------------
			
			
			/*
			
				double zssdv2   =1.0e0/(1.0e0+exp(-(V+3.0e0)/15.0e0));
				double tauzdv2  =3.50e0*exp(-(V/30.0e0)*(V/30.0e0))+1.50e0;
				double yssdv2   =1.0e0/(1.0e0+exp((V+33.50e0)/10.0e0));
				double tauydv2  =20.0e0/(1.0e0+exp((V+33.50e0)/10.0e0))+20.0e0;
				m2_inf=zssdv2;
				h2_inf=yssdv2;
				j2_inf=yssdv2;
				tau_m2=tauzdv2;
				tau_h2=tauydv2;
				tau_j2=1000.0/(1.0+exp((V+30.0)/10.0))+200.0;
			
			//tau_h2=1.0/(alpha_h2+beta_h2)+50.0;
			//tau_j2=7000.0/(1.0+exp((V+30.0)/10.0))+400.0;
			*/


			
			m2_inf=1.0/(1.0+exp(-(V+13.9)/8.0));
			h2_inf=1.0/(1.0+exp((V+50.3)/3.9));
			j2_inf=1.0/(1.0+exp((V+50.3)/3.9));
			alpha_m2=4.0/(1.0+exp(-(V-25.0)/20.0));
			beta_m2=3.5/(1.0+exp((V+110.0)/29.5));
			alpha_h2=0.016/(1.0+exp((V+59.0)/5.5));
			beta_h2=0.11/(1.0+exp(-(V+27.0)/6.5));
			tau_m2=1.0/(alpha_m2+beta_m2);
			tau_h2=1.0/(alpha_h2+beta_h2)+50.0;
			tau_j2=800.0/(1.0+exp((V+30.0)/10.0))+200.0;
			
			

            m2=m2_inf-(m2_inf-m2)*exp(-dt/tau_m2);
            h2=h2_inf-(h2_inf-h2)*exp(-dt/tau_h2);
            j2=j2_inf-(j2_inf-j2)*exp(-dt/tau_j2);
			
	        m=m_inf-(m_inf-m)*exp(-dt/tau_m);
	        h=h_inf-(h_inf-h)*exp(-dt/tau_h);
	        j=j_inf-(j_inf-j)*exp(-dt/tau_j);
	        d=d_inf-(d_inf-d)*exp(-dt/tau_d);
	        f=f_inf-(f_inf-f)*exp(-dt/tau_f);
	        X=X_inf-(X_inf-X)*exp(-dt/tau_X);
	        Ca=Ca+(-0.0001*I_si+0.07*(0.0001-Ca))*dt;
            zdv=zssdv-(zssdv-zdv)*exp(-dt/tauzdv);
            ydv=yssdv-(yssdv-ydv)*exp(-dt/tauydv);
	
			return I_ion;
}

////////////////////////////////////////////////////////////////////////////////
//! Set the standard initial conditions (which are defined in macros above).
////////////////////////////////////////////////////////////////////////////////
int get_initial_state(double *state_var)
{ 
		int idx,idy;
		// Standard initial conditions. 
		for(idy=0;idy<Blocknum;idy++)
		{
				for(idx=0;idx<Length;idx++)
				{
						/*
						V=-80.0;
						m=0.0;h=1.0;j=1.0;
						d=0.0;f=1.0;
						X=0.10;
						Ca=0.0002;
						zdv =0.0120892;ydv=0.999978;
						*/
					
						V=-78.90;
						m=0.005;
						h=0.95;	
						j=0.95;	
						d=0.0050;	
						f=0.99995;	
						X=0.090;	
						Ca=2.0e-4;
						zdv =0.0120892;ydv=0.999978;
						m2=0.0;h2=1.0;j2=0.0;
				}
		}
		  
		return(0);
}