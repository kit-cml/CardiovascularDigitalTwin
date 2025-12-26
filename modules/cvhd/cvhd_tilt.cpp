#include "cvhd_tilt.h"
#include <string.h>
#include <math.h>
#include <Rcpp.h>  // Rcpp header
using namespace Rcpp;

static	struct	ctable         /* Table of heart contraction capacitance */
{
	double	fctr; /* Maximum capacitance for scaling purposes. Min == 0 */
	unsigned long val[TBLSEGSPLUS2];
} ctbl = {
#include "tblc.txt"
};

static	struct	dctable        /* table of heart contraction cap. derivatives*/
{
	double	fctr; /* Not used. Calculated from ctbl.fctr * ds/dt */
	long val[TBLSEGSPLUS2];
} dctbl = {
#include "tbldcdt.txt"
};

// int main()
// {
// 	int m_sim = 1;
// 	if(m_sim==0)			// ������
// 		HD_kimoo();
// 	else if(m_sim == 1)		// ���������
// 		CV_kimoo();
// 	else					// ���ո�
// 		HDCV_kimoo();
// 	printf("\nClearance : %lf\n", m_d[ur]);
// 	return 0;
// }


void CV_kimoo()
{
	int i,i1,i2,i3,i4,ifcontinue,iplbnp,gainno, j;
	char buf[256];
	double Rgainmax, Rgainmin,Vgainmax,Vgainmin;
	double Rgainmax2, Rgainmin2,Vgainmax2,Vgainmin2;
	double Vvold;
	int failures=0, ifused;
	double xcee=1000./3600.*100.0;
	double ticks = 10;
	double dxdt[13]; /* dx/dt[], evaluated by "eqns" */
	double dt;

    reflexesOn=1;
    vreflexesOn=1;
    isave=1;
/* =========================== Parameter setting Normal ========================================== */
	fileopen();
	x[13] = 0.;
	// �ʱ��Ķ���� ����
	initeqnvars();
	// ANS ���� ��� aCoeff[], bCoeff[], pCoeff[]�� ����
	setupCoeffs(); 
	// �¿�ɽ� ���� �ð��� ���ö��̾� ��ȭ ���(�ɽ�Ȯ��� - �ɽǼ����) 
	btconst();
	// �Ķ���� estimation �ʱ� �з°��
	estimate(x);

	long kimoo = 0;
	while(x[13]<=100.)
	{
		//ptht = -5 + sin(x[13]*0.4*3.14159);			// �䰭�з�
		//dpthdt = cos(x[13]*0.4*3.14159)*0.4*3.14159;// �䰭�зº�ȭ��
		ptht = pth;	
		dpthdt = 0.0;	

		// �з����� ���� 7�� ����� ������ ���� ����
		initvalves(x);  
		// xpsp �� ��� ; �����
		fixvolume(x);    // Inserted part for reflex system  
		// �ɹڵ����� ���� �����ð��� ���� dt ���
		dt=6.*Tsystole(sigHR)/528.*0.5;

		sanode(x,dt);
		// �̺й����� �����
		eqns(dxdt, (int) x[16], x);
		// �̺й����� Ǯ��
		rk4(x, dxdt, x[16], dt, x);
		// 
		x[13] += dt;
		x[16] += Cinc(dt);			
		x[14] = Cl((int) x[16]);	// �½ɽ� ���ö��̾�
		x[15] = Cr((int) x[16]);	// ��ɽ� ���ö��̾�
		kimoo++;
		if(kimoo%5000==0) printf("CV: Time: %lf\n", x[13]);
	}
	fileclose();
}


//========================CV==========================================================>

/* ========== Inserted part for reflex system ========================= */
void saveS(double signal)
{
  top = (top + Slength - 1) % Slength; /* wraparound modulus arithmetic */
  Shist[top] =  signal;
}

void scaleSignal(double scale)
{
  register int i = 0;
  for (i=0; i<Slength; i++)
    Shist[i] *= scale;
}

void saveS2(double signal)
{
  top2 = (top2 + Slength - 1) % Slength; /* wraparound modulus arithmetic */
  Shist2[top2] =  signal;
}

void scaleSignal2(double scale)
{
  register int i = 0;
  for (i = 0; i < Slength; i++)
    Shist2[i] *= scale;
}
/* ========== Inserted part for reflex system ========================= */
/* Compute weighted sum of past pressures */
double sumResponse(double coeffs[], int start, int end)
{
  double sum = 0.0;  int i;
  for (i = start; i < end; i++)
    sum += coeffs[i] * Shist[(top + i) % Slength]; /* more modulus math */
  return sum;
}

/* Prepare a list of coeffs to match given triangle ramp parameters. */
void mkRamp(double* coeffs, double start, double peak, double end, double area)
{
  int i;
  double sum = 0.0;
  start /= Sgran; 
  peak /= Sgran; 
  end /= Sgran; /* Convert to index */

  for (i = start; i < peak; i++)
    sum += coeffs[i] = (i-((int)start))/(peak-start);
  
  for (i = peak; i < end; i++)
    sum += coeffs[i] = (((int)end) - i)/(end - peak);
  
  for (i = start; i < end; i++) 
    coeffs[i] *= area/sum; /* normalizing to required total sum
                              (analogous to area in continuous time) */
}

double sumResponse2(double coeffs[], int start, int end) 
{
  double sum = 0.0;  int i;
  for (i = start; i < end; i++) 
    sum += coeffs[i] * Shist2[(top2 + i) % Slength]; /* more modulus math */
  return sum;
}

/* Prepare a list of coeffs to match given triangle ramp parameters. */
void mkRamp2(double* coeffs, double start, double peak, double end, double area)
{
  int i;
  double sum = 0.0;
  start /= Sgran; peak /= Sgran; end /= Sgran; /* Convert to index */

  for (i = start; i < peak; i++) 
    sum += coeffs[i] = (i-((int)start))/(peak-start);
  for (i = peak; i < end; i++) 
    sum += coeffs[i] = (((int)end) - i)/(end - peak);
  for (i = start; i < end; i++)
    coeffs[i] *= area/sum; /* normalizing to required total sum 
			      (analogous to area in continuous time) */
}

/*****************************************************************************
 * aCoeff is to be a list of timing coefficients for alpha-sympathetic control.
 * bCoeff is coefficients for beta-sympathetic control.
 * pCoeff contains parasympathetic timing information.
 *****************************************************************************/

static double aCoeff[Slength], bCoeff[Slength], pCoeff[Slength];
static int aStart, aEnd, bStart, bEnd, pStart, pEnd;

void setupCoeffs() /* Here we define the shapes of coefficient arrays */
{
	scaleSignal(0.0); /*zero out everything*/
	// coeffs[], start, peak, end, area
	mkRamp(aCoeff, 2.0, 5.0, 30.0, 1.0);	// aCoeff[]�� �����Ű� ���� ��� ����
	aStart = 2.0 / Sgran; 
	aEnd = 30.0 / Sgran;

	mkRamp(bCoeff, 2.0, 5.0, 30.0, 1.0);	// bCoeff[]�� �����Ű� ���� ��� ����
	bStart = 2.0 / Sgran; 
	bEnd = 30.0 / Sgran;

	mkRamp(pCoeff, 0.0, 0.5, 1.0, 1.0);	// pCoeff[]�� �����Ű� ���� ��� ����
	pStart = 0.0 / Sgran; 
	pEnd = 1.0 / Sgran;
}


/* Reflex arc replacement when reflexes are off */
void NoReflex()
{
	if(!vreflexesOn && !reflexesOn) {
		sigHR = hr;			// �ɹڵ���
		sigCl = Clsys;		// ��������1
		sigCr = Crsys;		// ��������2
		sigRup = Rup;		// ��������1
		sigRsp = Rsp;		// ��������2
		sigRll1 = Rll1;		// ��������3
		sigRll2 = Rll2;		// ��������4
		sigRk  = Rk;		// ��������5

		sigVll1  = Vll01;	// venous tone
		sigVsp  = Vsp0;		// venous tone
		sigVup  = Vup0;		// venous tone
		sigVk   = Vk0;		// venous tone
	}
}

void NoVReflex()
{
	if(!vreflexesOn && !reflexesOn) {
		sigHR = hr;			// �ɹڵ���
		sigCl = Clsys;		// ��������1
		sigCr = Crsys;		// ��������2
		sigRup  = Rup;		// ��������1
		sigRsp  = Rsp;		// ��������2
		sigRll1  = Rll1;	// ��������3
		sigRll2  = Rll2;	// ��������4
		sigRk   = Rk ;		// ��������5
		
		sigVll1  = Vll01;	// venous tone
		sigVsp  = Vsp0;		// venous tone
		sigVup  = Vup0;		// venous tone
		sigVk   = Vk0;		// venous tone
	}
}

/* Reflex arc calculations, performed at ~2 times per beat granularity */
void Reflexes()
{
	//double i, r, v, p; /* DeBoer's lower-case deviation variables */
	double r, p, I, v, i, fac2; /* DeBoer's lower-case deviation variables */
	//double alphaResp, betaResp, paraResp, vResp, I;
	static double rho = 0.2   / 0.5088; /* Max Cl deviation / Max i */
	static double nu  = 750.0 / 0.5088; /* Max V0 deviation / Max i */


	fac2=(23./18.- 5./18.*cvptest/3.2);

	/* Calculate current levels of autonomic reflex activity based on past ABP*/
	alphaResp  = alphaGain  * sumResponse(aCoeff, aStart, aEnd) * 0.001; // Resistance
	alphaVResp = alphaVGain * sumResponse(aCoeff, aStart, aEnd) * 0.001; // Venous Unstressed Volume
	
	betaResp  = betaGain  * sumResponse(bCoeff, bStart, bEnd) * 0.001; // Heart rate and contractility
	paraResp  = paraGain  * sumResponse(pCoeff, pStart, pEnd) * 0.001; // Heart rate

	/* Interbeat interval (small-signal model) from DeBoer */

	i = fac2*((hrActive ? betaResp + paraResp : 0.0) - betaTone + paraTone);

	/* HR determined by both symp. and parasymp. responses */


	/* Systolic capacitance linear feedback, scaled to change Clsys and Crsys/3
	* by a maximum of 0.2 mmHg/ml.  This conforms to Guyton's assertion that
	* contractility can double with exercise, and stays anove simulation bound
	* of 0.2 for Clsys.
	*/

	p = rho * ((cActive ? betaResp : 0.0) - betaTone)*2; 
  
	/* Clsys and Crsys/3 deviations */

	/* Peripheral resistance (small-signal model) from DeBoer */

	// r = -1.25*((rActive ? alphaResp : 0.0) - alphaTone)*5.;
	r = -1. * ((rActive ? alphaResp : 0.0) - alphaTone);

	/* Venous zero-pressure volume (reflecting venous tone) feedback scaled for
	* a maximum of 500cc deviation from reference.  This comes from Guyton,
	* who says venous pooling can vary between 600cc and 2600cc from tonus.
	*/
	// v = nu * ((vActive ? alphaResp : 0.0) - alphaTone);
	v = ((vActive ? alphaVResp : 0.0) - alphaTone);

	/* Add either feedback signal deviation or pure tonus data 
	* to controlled variables.
	*/
	I = 60./hr +  i;

	sigHR = (I<0.25) ? 60/0.25 : 60./I;   /* max HR signal of 240 */
	if(sigHR>250)	sigHR = 250.0;	// �ɹڵ���1
	if(sigHR<0)		sigHR=0.0;		// �ɹڵ���2
	
	sigCl = Clsys+p;				// ��������1
	if (sigCl<0.2) sigCl = 0.2;		
	
	sigCr = Crsys + 3*p; 			// ��������2
	if (sigCr<0.6) sigCr = 0.2;	

	sigRup  = Rup + r;				// ��������1
	if (sigRup<0.1) sigRup = 0.1;
	
	sigRsp  = Rsp + r;				// ��������2
	if (sigRsp<0.1) sigRsp = 0.1;
	
	sigRll1 = Rll1+ r;				// ��������3
	if (sigRll1<0.1) sigRll1 = 0.1;
	
	sigRll2 = Rll2;					// ��������4
	
	sigRk   = Rk  + r;				// ��������5
	if (sigRk<0.1) sigRk = 0.1;

	sigVll1 = Vll01 + v * 0.15;		// ���ʺ���1
	if (sigVll1<0.0) sigVll1  = 0.0;
	
	sigVsp  = Vsp0 + v * 0.60;		// ���ʺ���3
	if (sigVsp<0.0) sigVsp  = 0.0;
	
	sigVup  = Vup0 + v * 0.20;		// ���ʺ��� 4
	if (sigVup<0.0) sigVup  = 0.0;
	
	sigVk   = Vk0  + v * 0.05;		// ���ʺ��� 5
	if (sigVk<0.0) sigVk   = 0.0;
}


/* Reflex arc calculations, performed at ~2 times per beat granularity */
void VReflexes()
{
  double alphaResp2;
  static double nu2  = 2756.*4.; /* Max V0 deviation / Max i */


  /* Calculate current levels of autonomic reflex activity based on past ABP*/
  alphaResp2 = alphaGain2 * sumResponse2(aCoeff, aStart, aEnd) * 0.001;

  /* Peripheral resistance (small-signal model) from DeBoer */

  r2 = -1.0*6.5*((rActive2 ? alphaResp2 : 0.0) - alphaTone2)*8.;

  /* Venous zero-pressure volume (reflecting venous tone) feedback scaled for
   * a maximum of 500cc deviation from reference.  This comes from Guyton,
   * who says venous pooling can vary between 600cc and 2600cc from tonus.
   */

  v2 = nu2*((vActive2 ? alphaResp2 : 0.0) - alphaTone2); 

  /* Add either feedback signal deviation or pure tonus data 
   * to controlled variables.
   */

  if(reflexesOn) { 
    sigRup  = sigRup + r2; 
    sigRsp  = sigRsp + r2; 
    sigRll1  = sigRll1 + r2; 
    sigRll2  = sigRll2; 
    sigRk   = sigRk  + r2; 

    sigVll1  = sigVll1 + v2*0.15; 
    sigVsp  = sigVsp + v2*0.60; 
    sigVup  = sigVup + v2*0.20; 
    sigVk   = sigVk  + v2*0.05; 
  }
  else {
    sigRup  = Rup + r2;    
    sigRsp  = Rsp + r2;    
    sigRll1  = Rll1 + r2;    
    sigRll2  = Rll2;    
    sigRk   = Rk  + r2;    

    sigVll1  = Vll01 + v2*0.15; 
    sigVsp  = Vsp0 + v2*0.60; 
    sigVup  = Vup0 + v2*0.20; 
    sigVk   = Vk0  + v2*0.05; 
  }
  if (sigRup  < 0.1) sigRup  = 0.1;
  if (sigRsp  < 0.1) sigRsp  = 0.1;
  if (sigRll1  < 0.1) sigRll1  = 0.1;
  if (sigRll2  < 0.1) sigRll2  = 0.1;
  if (sigRk   < 0.1) sigRk   = 0.1;
  if (sigVll1  < 0.0) sigVll1  = 0.0;  
  if (sigVsp  < 0.0) sigVsp  = 0.0;  
  if (sigVup  < 0.0) sigVup  = 0.0;  
  if (sigVk   < 0.0) sigVk   = 0.0;
}

void fixvolume(double x[])
{
	double diff;

    diff = bv 
		-(Vl0 + Va0 + sigVll1 + sigVsp + (sigVup+leakage) + sigVk + Vab0 + Vsup0 + Vinf0 + Vr0 + VPa0 + VPv0)
		-(xCl*(xpl-ptht) + Ca*(xpa-A_TH_FRAC*ptht) + Csup*(xpsup-ptht) + Cinf*(xpinf-ptht) +
			xpup*Cup + Vsp + Vll1 + xpk*Ck + Vab + xCr*(xpr-ptht) + CPa*(xpPa-ptht) + CPv*(xpPv-ptht));

    xpsp += diff/Csp;
}
/* End of inserted part for reflex system  */


double Cinc(double dt)
{
  return (dt * k2oTsys);
}

/*PUBLIC*/
double Cr(int i)
{
  if (i >= TBLSEGS)  return (Crdias);
  else  return (sigCr + ctbl.val[i] * kr1); /* ctbl.val is LONG! */
}

/*PUBLIC*/
double	Cl(int i)
{
  if (i >= TBLSEGS) return (Cldias);
  else return (sigCl + ctbl.val[i] * kl1);
}

/*PUBLIC*/
double	dCrdt(int i)
{
  if (i >= TBLSEGS) return (0.);
  else return (dctbl.val[i] * kr2);
}

/*PUBLIC*/
double dCldt(int i)
{
  if (i >= TBLSEGS) return (0.);
  else return (dctbl.val[i] * kl2);
}

double Tsystole(double hrate)
{
  return(0.30*sqrt(60./hrate));
}

void initeqnvars()
{
	LVVMax = -1000.0;
	LVVMin = 1000.0;
	// 12�� ����
    Vl0 = NVL0;			// LV
    Vr0 = NVR0;			// RV
    Va0 = NVA0;			// Artery
    Vll01 = NVLL01;		// legs1
    Vsp0 = NVSP0;		// Splanchnic
    Vk0 = NVK0;			// Kidney
    Vup0 = NVUP0;		// Upper
    Vsup0 = NVSUP0;		// SVC
    Vinf0 = NVINF0;		// IVC
    Vab0 = NVAB0;		// AVC
	VPa0 = NVPA0;		// PA
    VPv0 = NVPV0;       // PV
	double sumV = Vl0+Vr0+Va0+Vll01+Vsp0+Vk0+Vup0+Vsup0+Vinf0+Vab0+VPa0+VPv0;    
    // 15�� ����
	RPv = NRPV;			// Pulmonary Vein
    Rli = NRLI;			// LV in
    Rlo = NRLO;			// Lv out
    Rup = NRUP;			// uppper
    Rup2= NRUP2;		// upper
    Rsp = NRSP;			// Splanchnic1
    Rsp2= NRSP2;		// Splachnic2
    Rll1= NRLL1;		// Legs1
    Rll2= NRLL2;		// Legs2
    Rk  = NRK;			// Kidney1
    Rk2 = NRK2;			// Kidney2
    Rsup= NRSUP;		// SVC
    Rinf= NRINF;		// IVC
    Rab = NRAB;			// AVC
    Rro = NRRO;			// RV out
	double sumR = RPv+Rli+Rlo+Rup+Rup2+Rsp+Rsp2+Rll1+Rll2+Rk+Rk2+Rsup+Rinf+Rab+Rv+Rro;    

	// 12�� ���ö��̾�
    Ca = NCA;			// artery
    Cll1=NCLL1;			// legs
    Csp=NCSP;			// Splanchnic
    Cup=NCUP;			// Upper body
    Ck=NCK;				// Kidney
    Cab=NCAB;			// AVC
    Csup=NCSUP;			// SVC
    Cinf=NCINF;			// IVC
    CPa = NCPA;			// Pulmonary artery
    CPv = NCPV;			// Pulmonary vein
    Cldias = NCLDIAS;	// LV
    Clsys = NCLSYS;		// LV
    Crdias = NCRDIAS;	// RV
    Crsys = NCRSYS;		// RV

    bv = NBV;			// ���׺��� : 5700 mL
	printf("\nblood total volume sum = %lf\t bv = %lf\n", sumV, bv);
    pth = NPTH;			// �䰭�з� : -4.0
    hr = NHR;			// �ɹڵ��� : 72.0
    
    sigHR = NHR;		// HR �������ؼ�
    
	sigCl = Clsys;		// cardia contractility �������ؼ�
    sigCr = Crsys;		// cardia contractility �������ؼ�
    sigRup = Rup;		// ������������ ���ؼ�
    sigRsp = Rsp;		// ������������ ���ؼ�
    sigRll1 = Rll1;     // ������������ ���ؼ�
    sigRll2 = Rll2;		// ������������ ���ؼ�
    sigRk = Rk;			// ������������ ���ؼ�

    sigVll1 = Vll01;	// venous tone ���� ���ؼ�
    sigVsp = Vsp0;      // venous tone ���� ���ؼ�
    sigVup = Vup0;      // venous tone ���� ���ؼ�
    sigVk   = Vk0;		// venous tone ���� ���ؼ�
	if(m_bcrf)
	{
		// CRF�� �����κ��� ���������� ������ 8% ����.
		Rsp		+=	(Rsp*0.08);
		Rll1	+=	(Rll1*0.08);
		Rup		+=	(Rup*0.08);
		Rk		+=	(Rk*0.08);
		// CRF�� ������ ���� arterial compliance �� 8.57% �۴�.
		Csp		-=	(Csp*0.0857);
		Cll1	-=	(Cll1*0.0857);
		Cup		-=	(Cup*0.0857);
		Ck		-=	(Ck*0.0857);
		// CRF�� Hr �� 28.57% ����.
		hr		+=	(NHR*0.2857);	

		// CRF�� SV �� 35% �����ϴ� ��ŭ�� compliance �� ���� 
		Clsys *= 1.8;	//2.3;
		Crsys *= 1.8;	//2.3;
		// AP �� 8.645% ���� �� ������ bv ����
		// Normal �ΰ�� Pm = 88 + (120-88)/3 = 98.7 mmHg
		// 98.7 * 0.08645 = 8.53 mmHg
		// ���� CRF ȯ���� ��յ��ƾ��� 98.7 + 8.53 = 107.23 mmHg
	}
	
}



void initeqnvars_scale(double r_scale, double c_scale, double emax)
{
	
	LVVMax = -1000.0;
	LVVMin = 1000.0;
	// 12�� ����
    Vl0 = NVL0;			// LV
    Vr0 = NVR0;			// RV
    Va0 = NVA0;			// Artery
    Vll01 = NVLL01;		// legs1
    Vsp0 = NVSP0;		// Splanchnic
    Vk0 = NVK0;			// Kidney
    Vup0 = NVUP0;		// Upper
    Vsup0 = NVSUP0;		// SVC
    Vinf0 = NVINF0;		// IVC
    Vab0 = NVAB0;		// AVC
	VPa0 = NVPA0;		// PA
    VPv0 = NVPV0;       // PV
	double sumV = Vl0+Vr0+Va0+Vll01+Vsp0+Vk0+Vup0+Vsup0+Vinf0+Vab0+VPa0+VPv0;    
    // 15�� ����
	RPv  = NRPV;			// Pulmonary Vein
    Rli  = NRLI;			// LV in
    Rlo  = NRLO;			// Lv out
    Rup  = r_scale * NRUP;			// uppper
    Rup2 = NRUP2;		// upper
    Rsp  = r_scale * NRSP;			// Splanchnic1
    Rsp2 = NRSP2;		// Splachnic2
    Rll1 = r_scale * NRLL1;		// Legs1
    Rll2 = NRLL2;		// Legs2
    Rk   = r_scale * NRK;			// Kidney1
    Rk2  = NRK2;			// Kidney2
    Rsup = NRSUP;		// SVC
    Rinf = NRINF;		// IVC
    Rab  = NRAB;			// AVC
    Rro  = NRRO;			// RV out
	double sumR = RPv+Rli+Rlo+Rup+Rup2+Rsp+Rsp2+Rll1+Rll2+Rk+Rk2+Rsup+Rinf+Rab+Rv+Rro;    

	// 12�� ���ö��̾�
    Ca  	= c_scale * NCA;			// artery
    Cll1 	= c_scale * NCLL1;			// legs
    Csp 	= c_scale * NCSP;			// Splanchnic
    Cup 	= c_scale * NCUP;			// Upper body
    Ck 		= c_scale * NCK;				// Kidney
    Cab 	= NCAB;			// AVC
    Csup 	= NCSUP;			// SVC
    Cinf 	= NCINF;			// IVC
    CPa  	= NCPA;			// Pulmonary artery
    CPv  	= NCPV;			// Pulmonary vein
    Cldias  = NCLDIAS;	// LV
    // Clsys  	= NCLSYS;		// LV
    Clsys  	= 1/emax;		// LV
	Crdias  = NCRDIAS;	// RV
    Crsys  	= NCRSYS;		// RV

    bv = NBV;			// ���׺��� : 5700 mL
	// printf("\nblood total volume sum = %lf\t bv = %lf\n", sumV, bv);
    pth = NPTH;			// �䰭�з� : -4.0
    hr = NHR;			// �ɹڵ��� : 72.0
    
    sigHR = NHR;		// HR �������ؼ�
    
	sigCl = Clsys;		// cardia contractility �������ؼ�
    sigCr = Crsys;		// cardia contractility �������ؼ�
    sigRup = Rup;		// ������������ ���ؼ�
    sigRsp = Rsp;		// ������������ ���ؼ�
    sigRll1 = Rll1;     // ������������ ���ؼ�
    sigRll2 = Rll2;		// ������������ ���ؼ�
    sigRk = Rk;			// ������������ ���ؼ�

    sigVll1 = Vll01;	// venous tone ���� ���ؼ�
    sigVsp = Vsp0;      // venous tone ���� ���ؼ�
    sigVup = Vup0;      // venous tone ���� ���ؼ�
    sigVk   = Vk0;		// venous tone ���� ���ؼ�
	if(m_bcrf)
	{
		// CRF�� �����κ��� ���������� ������ 8% ����.
		Rsp		+=	(Rsp*0.08);
		Rll1	+=	(Rll1*0.08);
		Rup		+=	(Rup*0.08);
		Rk		+=	(Rk*0.08);
		// CRF�� ������ ���� arterial compliance �� 8.57% �۴�.
		Csp		-=	(Csp*0.0857);
		Cll1	-=	(Cll1*0.0857);
		Cup		-=	(Cup*0.0857);
		Ck		-=	(Ck*0.0857);
		// CRF�� Hr �� 28.57% ����.
		hr		+=	(NHR*0.2857);	

		// CRF�� SV �� 35% �����ϴ� ��ŭ�� compliance �� ���� 
		Clsys *= 1.8;	//2.3;
		Crsys *= 1.8;	//2.3;
		// AP �� 8.645% ���� �� ������ bv ����
		// Normal �ΰ�� Pm = 88 + (120-88)/3 = 98.7 mmHg
		// 98.7 * 0.08645 = 8.53 mmHg
		// ���� CRF ȯ���� ��յ��ƾ��� 98.7 + 8.53 = 107.23 mmHg
	}
	
}

void btconst() 
{
	//�ɽǼ���ð�
	double Tsys = Tsystole(sigHR); // time for contraction (seconds),
	//�ɽǼ���Ⱓ����Ÿ���׸�Ʈ/�ɽǼ���ð�=�ʴ絥��Ÿ���׸�Ʈ
	k2oTsys = SYSTOLESEGS/Tsys;  // number of data file segs per time; ds/dt 
	
	// scaling factor for left heart; dc/ds
	kl1 = (Cldias - sigCl)/ctbl.fctr; 
	// Scaling factor for dc/dt.  Table is in dc/ds (per segment).  Convert dc/dt to cap per time by chain rule
	kl2 = kl1 * k2oTsys;  
	
	// scaling factor for right heart; dc/ds
	kr1 = (Crdias - sigCr)/ctbl.fctr; 
	// scaling factor for dcdt on right; dc/dt
	kr2 = kr1 * k2oTsys; 
}

void estimate(double x[])
{
	double a[14][14], b[14];
	int i=0;
	int k=0;
  	double T = 60./hr;	// �ɹڵ� �ֱ�
	double Tsys = Tsystole(hr);	// �ɽǼ���ð�
	double Tdias = T - Tsys;	// �ɽ�Ȯ��ð�
	//  printf("HR = %f, T = %f, Tsys = %f, pth=%f\n",hr,T,Tsys,pth);
	//  printf("Cldias=%f, Crdias=%f, Ca=%f, Cup=%f, Ck=%f, Csp=%f\n",Cldias,Crdias,Ca,Cup,Ck,Csp);
	//  printf("Cll1=%f, Csup=%f, Cab=%f, Cinf=%f, CPa=%f, CPv=%f\n",Cll1,Csup,Cab,Cinf,CPa,CPv);

	a[0][0]  = Cldias;
	a[1][0]  = 0.;
	a[2][0]  = Crdias;
	a[3][0]  = 0.;
	a[4][0]  = Ca;
	a[5][0]  = Cup;
	a[6][0]  = Ck;
	a[7][0]  = Csp;
	a[8][0]  = Cll1;
	a[9][0]  = Csup;
	a[10][0] = Cab;
	a[11][0] = Cinf;
	a[12][0] = CPa;
	a[13][0] = CPv;

	a[0][1]  = Cldias;
	a[1][1]  = -Clsys;
	a[2][1]  = -Crdias;
	a[3][1]  = Crsys;
	a[4][1]  = 0.;
	a[5][1]  = 0.;
	a[6][1]  = 0.;
	a[7][1]  = 0.;
	a[8][1]  = 0.;
	a[9][1]  = 0.;
	a[10][1] = 0.;
	a[11][1] = 0.;
	a[12][1] = 0.;
	a[13][1] = 0.;

	a[0][2]  = 0.;
	a[1][2]  = 0.;
	a[2][2]  = Tdias/T*(Rup)/(Rsup);
	a[3][2]  = 0.;
	a[4][2]  = 1.;
	a[5][2]  = -1.;
	a[6][2]  = 0.;
	a[7][2]  = 0.;
	a[8][2]  = 0.;
	a[9][2]  = -a[2][2];
	a[10][2] = 0.;
	a[11][2] = 0.;
	a[12][2] = 0.;
	a[13][2] = 0.;

	a[0][3]  = Cldias;
	a[1][3]  = -Clsys;
	a[2][3]  = 0.;
	a[3][3]  = -Tsys/(Rro);
	a[4][3]  = 0.;
	a[5][3]  = 0.;
	a[6][3]  = 0.;
	a[7][3]  = 0.;
	a[8][3]  = 0.;
	a[9][3]  = 0.;
	a[10][3] = 0.;
	a[11][3] = 0.;
	a[12][3] = -a[3][3];
	a[13][3] = 0.;

	a[0][4]  = Cldias;
	a[1][4]  =-Clsys-Tsys/(Rlo);
	a[2][4]  = 0.;
	a[3][4]  = 0.;
	a[4][4]  = Tsys/(Rlo);
	a[5][4]  = 0.;
	a[6][4]  = 0.;
	a[7][4]  = 0.;
	a[8][4]  = 0.;
	a[9][4]  = 0.;
	a[10][4] = 0.;
	a[11][4] = 0.;
	a[12][4] = 0.;
	a[13][4] = 0.;

	a[0][5]  = Cldias/T;
	a[1][5]  =-Clsys/T;
	a[2][5]  = 0.;
	a[3][5]  = 0.;
	a[4][5]  =-1./(Rup)-1./(Rk)-1./(Rsp)-1./(Rll1);
	a[5][5]  = 1./(Rup);
	a[6][5]  = 1./(Rk);
	a[7][5]  = 1./(Rsp);
	a[8][5]  = 1./(Rll1);
	a[9][5]  = 0.;
	a[10][5] = 0.;
	a[11][5] = 0.;
	a[12][5] = 0.;
	a[13][5] = 0.;

	a[0][6]  = 0.;
	a[1][6]  = 0.;
	a[2][6]  = 0.;
	a[3][6]  = 0.;
	a[4][6]  = 0.;
	a[5][6]  = 0.;
	a[6][6]  = 1./(Rk2);
	a[7][6]  = 1./(Rsp2);
	a[8][6]  = 1./(Rll2);
	a[9][6]  = 0.;
	a[10][6] = -1./(Rk2)-1./(Rsp2)-1./(Rll2)-1./(Rab);
	a[11][6] = 1./(Rab);
	a[12][6] = 0.;
	a[13][6] = 0.;
	
	// printf("Rup=%f, Rk=%f, Rsp=%f, Rll1=%f, Rsup=%f\n",Rup,Rk,Rsp,Rll1,Rsup);
	// printf("Rll2=%f, Rk2=%f, Rsp2=%f, Rab=%f, Rinf=%f\n",Rll2,Rk2,Rsp2,Rab,Rinf);

	a[0][7]  = 0.;
	a[1][7]  = 0.;
	a[2][7]  = 0.;
	a[3][7]  = 0.;
	a[4][7]  = 1.;
	a[5][7]  = 0.;
	a[6][7]  = 0.;
	a[7][7]  = -1.-(Rsp)/(Rsp2);
	a[8][7]  = 0.;
	a[9][7]  = 0.;
	a[10][7] = (Rsp)/(Rsp2);
	a[11][7] = 0.;
	a[12][7] = 0.;
	a[13][7] = 0.;

	a[0][8]  = 0.;
	a[1][8]  = 0.;
	a[2][8]  = 0.;
	a[3][8]  = 0.;
	a[4][8]  = 1.;
	a[5][8]  = 0.;
	a[6][8]  = 0.;
	a[7][8]  = 0.;
	a[8][8]  = -1.-(Rll1)/(Rll2);
	a[9][8]  = 0.;
	a[10][8] = (Rll1)/(Rll2);
	a[11][8] = 0.;
	a[12][8] = 0.;
	a[13][8] = 0.;

	a[0][9]  = 0.;
	a[1][9]  = 0.;
	a[2][9]  = 0.;
	a[3][9]  = 0.;
	a[4][9]  = 1.;
	a[5][9]  =-1.-(Rup)/(Rup2);
	a[6][9]  = 0.;
	a[7][9]  = 0.;
	a[8][9]  = 0.;
	a[9][9]  = (Rup)/(Rup2);
	a[10][9] = 0.;
	a[11][9] = 0.;
	a[12][9] = 0.;
	a[13][9] = 0.;

	a[0][10]  = 0.;
	a[1][10]  = 0.;
	a[2][10]  = 0.;
	a[3][10]  = 0.;
	a[4][10]  = 1.;
	a[5][10]  = 0.;
	a[6][10]  = -1.-(Rk)/(Rk2);
	a[7][10]  = 0.;
	a[8][10]  = 0.;
	a[9][10]  = 0.;
	a[10][10] = (Rk)/(Rk2);
	a[11][10] = 0.;
	a[12][10] = 0.;
	a[13][10] = 0.;

	a[0][11]  = Cldias/Tdias;
	a[1][11]  =-Clsys/Tdias;
	a[2][11]  = 1./(Rsup)+1./(Rinf);
	a[3][11]  = 0.;
	a[4][11]  = 0.;
	a[5][11]  = 0.;
	a[6][11]  = 0.;
	a[7][11]  = 0.;
	a[8][11]  = 0.;
	a[9][11]  = -1./(Rsup);
	a[10][11] = 0.;
	a[11][11] =-1./(Rinf);
	a[12][11] = 0.;
	a[13][11] = 0.;

	a[0][12]  = Cldias;
	a[1][12]  =-Clsys;
	a[2][12]  = 0.;
	a[3][12]  = 0.;
	a[4][12]  = 0.;
	a[5][12]  = 0.;
	a[6][12]  = 0.;
	a[7][12]  = 0.;
	a[8][12]  = 0.;
	a[9][12]  = 0.;
	a[10][12] = 0.;
	a[11][12] = 0.;
	a[12][12] = -T/(RPv);
	a[13][12] = -a[12][12];

	a[0][13]  = Cldias+Tdias/(Rli);
	a[1][13]  =-Clsys;
	a[2][13]  = 0.;
	a[3][13]  = 0.;
	a[4][13]  = 0.;
	a[5][13]  = 0.;
	a[6][13]  = 0.;
	a[7][13]  = 0.;
	a[8][13]  = 0.;
	a[9][13]  = 0.;
	a[10][13] = 0.;
	a[11][13] = 0.;
	a[12][13] = 0.;
	a[13][13] =-Tdias/(Rli);

	/*	i=0;
	k=0;
	for (i=0; i<14; i++)
	  for (k=0; k<14; k++)
	  printf("a[%d][%d] = %e\n", i, k, a[k][i]); */

	// LV dias
	b[0]  = bv	-(Va0 + Vll01 + Vsp0 + Vup0 + Vk0 + Vab0 + Vr0 + VPa0 + VPv0 + Vl0 + Vsup0 + Vinf0)	// ZPFV
				+pth*(Cldias + Crdias + CPa + CPv + Cinf + Csup + (Ca)*A_TH_FRAC);	// �䰭������ TMP������ ����
	
	double thora = pth*(Cldias + Crdias + CPa + CPv + Cinf + Csup + (Ca)*A_TH_FRAC);
	// printf("thora = %lf\n", thora);
	// printf("b[0] = %lf\n", b[0]);

	b[1]  = pth*(Cldias-Clsys-Crdias+Crsys);
	b[2]  = 0.;							// RV dia
	b[3]  = pth*(Cldias-Clsys);	
	b[4]  = pth*(Cldias-Clsys);			// Systemic Artery
	b[5]  = pth*(Cldias-Clsys)/T;		// Upper body
	b[6]  = 0.;							// Kidney
	b[7]  = 0.;							// Splanchnic
	b[8]  = 0.;							// Lower limb
	b[9]  = 0.;							// SVC
	b[10] = 0.;							// AVC
	b[11] = pth*(Cldias-Clsys)/Tdias;	// IVC
	b[12] = b[4];						// Pulmonary Artery
	b[13] = b[4];						// Pulmonary Vein

	// for(i=0; i<14; i++)		// kimoo
	// 	printf("thorax volume b[%d] = %lf\n", i, b[i]);

    // printf("====== Initial Parameter =================================\n");
    // printf("bv\t= %f \nVup0\t= %f \nVsp0\t= %f \nVk0\t= %f \nVll01\t= %f\n",bv,Vup0,Vsp0,Vk0,Vll01);
    // printf("Rsp2\t= %f \nCsp\t= %f \nCk\t= %f \nCll\t= %f \nCab\t= %f\n",Rsp2,Csp,Ck,Cll1,Cab);
    // printf("Cldias\t= %f \nCrdias\t= %f \nCPa\t= %f \nCa\t= %f\n",Cldias,Crdias,CPa,Ca);
    // printf("====== End of Initial Parameter ==========================\n");

	// ���콺 ���� �ҰŹ�
	lineqs(a,b);	
	
	// put the estimated pressure vals in x[] using macros
	xpl   = b[0]; 
	xpr   = b[2];
	xpa   = b[4];
	xpup  = b[5];
	xpk   = b[6];
	xpsp  = b[7];
	xpll1 = b[8];
	xpsup = b[9];
    xpab  = b[10];
	xpinf = b[11];
	xpPa  = b[12];
	xpPv  = b[13];
	
	// printf("\n Volume error\n = bv - ZPFV + C*Pth - C*P\n = %e\n", 
	// 	bv-(Va0+Vll01+Vsp0+Vup0+Vk0+Vab0+Vr0+VPa0+VPv0+Vl0+Vsup0+Vinf0)
	// 	+pth*(Cldias+Crdias+CPa+CPv+Cinf+Csup+(Ca)*A_TH_FRAC)
	// 	-(Cldias*b[0] + Crdias*b[2] + Ca*b[4] + Cup*b[5] + Ck*b[6] + Csp*b[7] + Cll1*b[8] 
	// 	+ Csup*b[9] + Cab*b[10] + Cinf*b[11] + CPa*b[12] + CPv*b[13]));

	// // kimoo
	// printf("\nvolume b[0] = %lf\n", Cldias*b[0]);
	// printf("volume b[2] = %lf\n", Crdias*b[2]);
	// printf("volume b[4] = %lf\n", Ca*b[4]);
	// printf("volume b[5] = %lf\n", Cup*b[5]);
	// printf("volume b[6] = %lf\n", Ck*b[6]);
	// printf("volume b[7] = %lf\n", Csp*b[7]);
	// printf("volume b[8] = %lf\n", Cll1*b[8]);
	// printf("volume b[9] = %lf\n", Csup*b[9]);
	// printf("volume b[10] = %lf\n", Cab*b[10]);
	// printf("volume b[11] = %lf\n", Cinf*b[11]);
	// printf("volume b[12] = %lf\n", CPa*b[12]);
	// printf("volume b[13] = %lf\n\n", CPv*b[13]);

    x_t  = 0.0;
    xCl = Cldias;
    xCr = Crdias;
	x[5]= x[4];		// �ٸ��з� ; �ʿ����

/*	i = 0;
	for (i=0; i<17; i++)
	  fprintf(fp000,"x[%d] = %fF;\n", i, x[i]); 

	fclose(fp000);  */

	sigVup  = Vup0;
	sigVk   = Vk0;
	sigVsp  = Vsp0;
	sigVll1 = Vll01;
	Vsp = Csp*b[7];
	Vll1 = Cll1*b[8];
	Vab = Cab*b[10];

//	printf("====== Initial Estimate =================================\n");
//  printf("Pup=%f,Psp=%f,Pk=%f,Pll1=%f Pab=%f Psup=%f Pinf=%f\n",xpup,xpsp,xpk,xpll1,xpab,xpsup,xpinf);
//  printf("Vsp=%f,Vab=%f,Vll1=%f\n",Vsp, Vab,Vll1);
//  printf("====== End of Initial Estimate ==========================\n");
/*  x[0] = 9.22;
	x[1] = 83.5;
    x[2] = 9.89;
    x[3] = 10.6;        
    x[4] = 9.48;        
    x[5] = 9.48;        
    x[6] = 5.54;        
    x[7] = 5.28;        
    x[8] = 4.65;        
    x[9] = 4.65;                
    x[10] = 3.5;
    x[11] = 16.1;
    x[12] = 10.1;
    x[13] = 0.0;
    x[14] = 10.0;
    x[15] = 20.0;
    x[16] = 0.0;    */
}

/*PUBLIC*/
int lineqs (double A[][N_PARAM], double B[])
{	
	int i,j,k;
	
	for (k=0; k<N_PARAM; k++) {			// N : 14
		// �밢����� 0 �̸� ����
		if (fabs(A[k][k])<EPS) {	// EPS : 0.00001			
			printf ("Error in lineqs.c\n");
			return (-1);
		}
		// normalize the pivot row
		for (j=k+1; j<N_PARAM; j++) 
			A[j][k] = A[j][k]/A[k][k];

		B[k] = B[k]/A[k][k];
		A[k][k] = 1.;

		// eliminate k(th) column elements except for pivot 
		for (i=0; i<N_PARAM; i++) {
			if (i!=k && A[k][i]!=0.) {
				for (j=k+1; j<N_PARAM; j++)
					A[j][i] -= A[k][i] * A[j][k];
				B[i] -= A[k][i] * B[k];
				A[k][i] = 0.;
			}
		}
	}
	return (0);
}

void initvalves(double x[])
{
	DLI = (xpPv >= xpl);	// �½ɽ� �Ա� ���
	DLO = (xpl  >= xpa);	// �½ɽ� �ⱸ ���
	DLLI= (xpll1>= xpab);	// �������� ���
	DRI1= (xpup >= xpsup);	// �������� ���
	DRISUP = (xpsup >= xpr);	// ��ɽ� �Ա�
	DRIINF = (xpinf >= xpr);	// ��ɽ� �Ա�2
	DRO = (xpr  >= xpPa);		// ��ɽ� �ⱸ
}

/* Changed part for reflex system   */
/*PUBLIC*/
void sanode(double x[], double dt)  
{
	static double cum_hr = 0.0, cum_t = 0.0;
	static double cum_t2 , cum_abp = 0.0, cum_abp2 = 0.0, cum_tt=0.0; 
	static int abp_n = 0, n = 0,iiii=0;
	static double sum_hr = 0.0 , sum_abp = 0.0, sum_r = 0.0, sum_cvp=0.0; 
	static double sum_hr2 = 0.0, sum_abp2=0.0, sum_cvp2=0.0,sum_t=0.0,sum_strv=0.0; 
	static double sum_bv = 0.0, sum_lbnp=0.0,pll1avg,pll2avg,pspavg,pabavg; 
	static int ind_rp=0,ind_ii=0,sum_n = 0,nbeat=0,fileopenfirst,irecord=0,iwrite=0;
	//  double s,s2; /* instantaneous baroreceptor (ascending nerve) signal */
	double pai=3.141592,alphat,newabp; 
	static double bpmax=-1.e10,bpmin=1.e10,cvpmin=1.e10,cvpmax=-1.e10,hrmax=-1.e10,hrmin=1.e10;
	double systbp,diasbp,hrrec,cvprec;
	static double senabp,sencvp;

	double PAbias_cs = (TILT_ENABLED ? carotid_bias_mmHg(x[13]) : 0.0); // Hydrostatic bias sensed by carotid artery

	cum_t2 += dt;
	cum_tt += dt;
	abp_n++;
	sum_n++;

	// cum_abp += x[1]*dt; //x[1] = xpa arterial pressure, carotid sinus reseptor 
	cum_abp += (x[1] + PAbias_cs)*dt; //x[1] = xpa arterial pressure, carotid sinus reseptor 

	cum_abp2 += x[9]*dt; // Peripheral Venous Pressure
	sum_cvp += x[9]*dt;

	prevtime = presenttime;
	presenttime = x[13];

/* ========== Inserted part for the recording of data ===============================*/
	if(bpmax < x[1]) bpmax=x[1];
	if(bpmin > x[1]) bpmin=x[1];
	if(cvpmax < x[9]) cvpmax=x[9];
	if(cvpmin > x[9]) cvpmin=x[9];
	if(hrmax < sigHR) hrmax=sigHR;
	if(hrmin > sigHR) hrmin=sigHR;
/* ==================================================================================*/
	if (cum_t2 > Sgran) { 
		if(iiii==0) {
			senabp = cum_abp/abp_n;
			sencvp = cum_abp2/abp_n;
			iiii = 1;
		}   
		/* save signal for the last 40 milliseconds */
		newabp = senabp;
		s = 18.0*atan((senabp - aSetpoint)/18.0);  /* from DeBoer */
		s2 = 10.0*atan((sencvp - aSetpoint2)/10.0);  
		cvptest = sencvp;
		sum_n = 0.0;
		saveS(s); /* enqueue this average pressure */
		saveS2(s2); /* enqueue this average pressure */
		cum_t2 -= Sgran; 
		//    abp_n = 0; cum_abp = 0; cum_abp2 = 0; cum_tt=0.0; 

		bool allow = (beat_counter >= REFLEX_GATE_BEATS); // NEW: aktif setelah N beat
		if (reflexesOn && allow)  Reflexes();  else NoReflex();
		if (vreflexesOn && allow) VReflexes(); else NoVReflex();
	}    
	cum_hr += sigHR;
	cum_t  += dt;
	sum_strv += qlo*dt;
	n++;

	/* 
	* Wait until area under the hr signal vs. time curve reaches 1.00,
	* then start the next beat, as long as we have passed the absolute
	* refractory period of 1/5 of a  beat length since systole.
	* Setting cum_t to -0.1 gives a 0.1 sec P-R conduction delay.
	*/

	LVV = Vl0+Cl((int) x[16])*(xpl-pth);
	if(LVV > LVVMax) LVVMax=LVV;
	if(LVV < LVVMin) LVVMin=LVV;

	if ((cum_t*cum_hr/n >= 60.0) && (x[16] > TBLSEGS*1.2)) {
		/* start a new beat */
		beat_counter++; 
		sum_strv=0.0;
		systbp=bpmax;
		diasbp=bpmin;
		cvprec=(cvpmax+cvpmin)/2.;
		hrrec=(hrmax+hrmin)/2.;
		bpmax=-1.e10;
		bpmin=1.e10;
		cvpmin=1.e10;
		cvpmax=-1.e10;
		hrmax=-1.e10;
		hrmin=1.e10;
		x[16] = 0.0; /* reset tblc index, which starts a beat. */
		
		/* reset summation "IPFM" integral */
		cum_hr = 0.0; 
		cum_t = 0.0; 
		n = 0; 

		senabp=cum_abp/cum_tt;
		sencvp=cum_abp2/cum_tt;

		cvp=cum_abp2/cum_tt;
		abp_n = 0; cum_abp = 0; cum_abp2 = 0, cum_tt=0.0; 
		btconst(); /* reset simulation constants for next beat */

		StrokeVolume = LVVMax-LVVMin;
		LVVMax=-1000.0; LVVMin=1000.0;
		fprintf(fp_sv, "%lf,%lf\n", x[13], StrokeVolume);
	}
}

void eqns(double dxdt[], int i, double x[]) 
{
	double pai=3.141592;

	double Cll01 = NCLL1;
	double Csp0 = NCSP;
	double Cab0 = NCAB;

	// ��ü �����з�

	// Bias original value is 0 
	double pbias1 = pbias_leg(x[13]);	// Will result negative pressure
	double pbias3 = pbias_spl(x[13]);
	double pbias4 = pbias_abv(x[13]);
	double dpbiasdt1 = 0.0;
	double dpbiasdt3 = 0.0;
	double dpbiasdt4 = 0.0;

	// Transmural Pressure is increasing due to Negative Bias Pressure
	double dPtran1 = x[4] - pbias1;	// legs tmp
	double dPtran3 = x[3] - pbias3;	// Splach tmp
	double dPtran4 = x[7] - pbias4;	// AVC tmp

	double dvll1max = 1000.0;
	double dvspmax = 1500.0;
	double dvabmax = 650.0;
	
	if(dPtran1>0.0) {	// legs tmp
		double temm = pai*Cll01/2.0/dvll1max;
		Cll1 = Cll01/(1.0+temm*temm*dPtran1*dPtran1);
		Vll1 = 2.0*dvll1max/pai*atan(temm*dPtran1);
	} else {
		Cll1 = Cll01*exp(dPtran1*Cll01/Vll01);
		Vll1 = Vll01*(exp(dPtran1*Cll01/Vll01) - 1.0);
	}

	if(dPtran3 > 0.0) {	// Splach tmp
		double temm = pai*Csp0/2.0/dvspmax;
		Csp = Csp0/(1.0+temm*temm*dPtran3*dPtran3);
		Vsp = 2.0*dvspmax/pai*atan(temm*dPtran3);
	} else {
		Csp = Csp0*exp(dPtran3*Csp0/Vsp0);
		Vsp = Vsp0*(exp(dPtran3*Csp0/Vsp0) - 1.0);
	}

	if(dPtran4 > 0.0) {	// AVC tmp
		double temm = pai*Cab0/2.0/dvabmax;
		Cab = Cab0/(1.0+temm*temm*dPtran4*dPtran4);
		Vab = 2.0*dvabmax/pai*atan(temm*dPtran4);
	} else {
		Cab = Cab0*exp(dPtran4*Cab0/Vab0);
		Vab = Vab0*(exp(dPtran4*Cab0/Vab0) - 1.0);
	}
	/* ============================================================== */

	// ����
	qli =	DLI ? (xpPv - xpl)/Rli  : 0.;
	qlo =	DLO ? (xpl - xpa)/Rlo  : 0.;
	qup1 =	(xpa - xpup)/sigRup;
	qup2 =	DRI1 ? (xpup - xpsup)/Rup2 : 0.;
	qk1  =  (xpa - xpk )/sigRk;
	qk2  =  (xpk - xpab )/Rk2;
	qsp1 =  (xpa - xpsp)/sigRsp;
	qsp2 =  (xpsp - xpab)/Rsp2;
	qll1 =  (xpa - xpll1)/sigRll1;
	qll2 =	DLLI ? (xpll1 -xpab)/sigRll2 : 0.0;
	qab =	(xpab -xpinf)/Rab;
	qsup =	DRISUP  ? (xpsup - xpr)/Rsup   : 0.0;
	qinf =	DRIINF  ? (xpinf - xpr)/Rinf   : 0.0;
	qri =	qsup+qinf;
	qro =	DRO ? (xpr - xpPa)/Rro  : 0.;
	qpv =   (xpPa - xpPv)/RPv;


	// �зº�ȭ��
	dpldt =		((ptht-xpl)*dCldt(i)+qli-qlo)/Cl(i) + dpthdt;
	dpadt =		(qlo-(qup1+qsp1+qll1+qk1))/Ca + A_TH_FRAC*dpthdt; // Aorta
	dpupdt =	(qup1-qup2)/Cup ;
	dpkdt =		(qk1-qk2)/Ck;
	dpspdt =	(qsp1-qsp2)/Csp;
	dpll1dt =	(qll1-qll2)/Cll1;
	dpll2dt =	1.0;
	dpabdt =	(qk2+qsp2+qll2-qab)/Cab;
	dpsupdt =	(qup2-qsup)/Csup + dpthdt; // Superior Vena Cava
	dpinfdt =	(qab-qinf)/Cinf + dpthdt; // Inferior Vena Cava
	dprdt =		((ptht-xpr)*dCrdt(i)+qri-qro)/Cr(i) + dpthdt; 
	dpPadt =	(qro-qpv)/CPa + dpthdt; // Pulmonary Artery
	dpPvdt =	(qpv-qli)/CPv + dpthdt; // Pulmonary Vein
	/* ============================================================== */

	double volll1 = Cll1*xpll1+Vll01;

    // ===== Logging(opsional) =====
    if (isave && x[13] >= next_write) {
        fprintf(fp_pressure,"%.3f,%f,%f,%f,%d\n",
                x[13], xpa, qup2+qk2+qsp2+qll2, LVV, beat_counter);
        fprintf(fp_hr,"%.3f,%f\n", x[13], sigHR);
        fprintf(fp_compliance,"%.3f,%f,%f\n", x[13], sigCl, sigCr);
        fprintf(fp_volume,"%f,%f,%f,%f,%f,%f,%f\n",
                x[13], sigVll1, sigVsp, sigVk, sigVup, LVV, bv);
        fprintf(fp_Q,"%.3f, %f, %f, %f, %f, %f, %f\n",
                	 x[13], qli, qlo, qll1, qsp1, qk1, qup1);
        fprintf(fp_resistance,"%.3f,%f,%f,%f,%f\n",
                x[13], sigRup, sigRsp, sigRk, sigRll1);
        fprintf(fp_pv,"%.3f,%f,%f\n", x[13], xpl, LVV);
        next_write += dtw;
    }
}

void rk4(double y[], double dydx[], double x, double h, double yout[])
{
     double hh,h6,dym[13],dyt[13],yt[17];
     int xh,i;

     hh=h*0.5;
     h6=h/6.0;
     xh=x+Cinc(hh);
     for(i=13; i<=16; i++) 
	 {
       yt[i]=y[i];
	 }

     for(i=0; i<=12; i++) 
	 {
       yt[i]=y[i]+hh*dydx[i];
	 }
     eqns(dyt, xh,yt);

	 for(i=0; i<=12; i++) 
	 {
       yt[i]=y[i]+hh*dyt[i];
	 }
     eqns(dym, xh,yt);

	 for(i=0; i<=12; i++) 
	 {
       yt[i]=y[i]+hh*dym[i];
       dym[i] += dyt[i];
	 }
     eqns(dyt, (int)(x+Cinc(h)),yt);

	 for(i=0; i<=12; i++) 
	 {
       yout[i]=y[i]+h6*(dydx[i]+dyt[i]+2.0*dym[i]);
	 }
}

void fileopen()
{
 	fp000 = fopen("output.csv","wt");
	
	fp_pressure = fopen("pressure.csv", "wt");
	fprintf(fp_pressure, "time,pressure,flow_total,volume,beat\n");

	fp_compliance = fopen("compliance.csv", "wt");
	fprintf(fp_compliance, "time,left_ventricle,right_ventricle\n");

	fp_Q = fopen("Q.csv", "wt");
	fprintf(fp_Q, "time,LV_in,LV_out,leg,splanchnic,kidney,upper_body\n");

	fp_resistance = fopen("resistance.csv", "wt");
	fprintf(fp_resistance, "time,upper_body,splanchnic,kidney,leg\n");

	fp_volume = fopen("volume.csv", "wt");
	fprintf(fp_volume, "time,leg,splanchnic,kidney,upper_body,LV,blood_total\n");

	fp_hr = fopen("hr.csv", "wt");
	fprintf(fp_hr, "time,heart_rate\n");

	fp_pv = fopen("pv.csv", "wt");
	fprintf(fp_pv, "time,pressure,volume\n");

	fp_sv = fopen("sv.csv", "wt");
	fprintf(fp_sv, "time,stroke_volume\n");

}

void fileclose()
{
	fclose(fp000);
	fclose(fp_pressure);
	fclose(fp_compliance);
	fclose(fp_Q);
	fclose(fp_resistance);
	fclose(fp_volume);
	fclose(fp_hr);
	fclose(fp_pv);
	fclose(fp_sv);
}

// Set ANS gains
void set_ans_gains(double alpha, double alphaV, double beta, double para) {
	alphaGain = alpha;
	alphaVGain = alphaV;
	betaGain = beta;
	paraGain = para;
}

// Set tone & set-point 
void set_ans_tones(double alphaToneIn, double betaToneIn,double paraToneIn,
                   double aSetpointIn, double aSetpoint2In) {
  alphaTone   = alphaToneIn;
  betaTone    = betaToneIn;
  paraTone	  = paraToneIn;
  aSetpoint   = aSetpointIn;
  aSetpoint2  = aSetpoint2In;
}


void set_reflex_gate_beats(int beats) {
  if (beats < 0) beats = 0;
  REFLEX_GATE_BEATS = beats;
}

void set_tilt(double tstart, double tdt_on, double tduration, double tdt_ret, double degree) {
    TILT_START = tstart;
    TILT_ENABLED = 1;
	TILT_DT_ON = tdt_on;
	TILT_DT_RET = tdt_ret;
	TILT_TILT = tduration;
	TILT_END = tstart + tdt_on + tduration + tdt_ret;
	TILT_ALPHA_MAX = degree;
}

double deg2rad(double d){ return d * 3.14159265358979323846 / 180.0; }

double tilt_angle(double t) {
    if (!TILT_ENABLED) return 0.0;
    if (t < TILT_START) return 0.0;

    double t0 = TILT_START;

    // Onset
    if (t <= t0 + TILT_DT_ON) {
        return TILT_ALPHA_MAX * 0.5 * (1 - cos(M_PI * (t - t0) / TILT_DT_ON));
    }
    // Hold
    if (t <= t0 + TILT_DT_ON + TILT_TILT) {
        return TILT_ALPHA_MAX;
    }
    // Return
    if (t <= t0 + TILT_DT_ON + TILT_TILT + TILT_DT_RET) {
        double t_rel = t - (t0 + TILT_DT_ON + TILT_TILT);
        return TILT_ALPHA_MAX * 0.5 * (1 + cos(M_PI * t_rel / TILT_DT_RET));
    }
    return 0.0;
}


double carotid_bias_mmHg(double t){
    double theta = tilt_angle(t);
    
	if(deg2rad(theta) <= 0.0) 
		return 0.0;
    
	const double PA_PER_MMHG = 133.322; // Pa per mmHg
    
	double dP = -(TILT_RHO_BLOOD * TILT_G * TILT_H_CAROTID_M / PA_PER_MMHG) * sin(deg2rad(theta));
    
	return dP;
}

// Bias transmural kompartemen vena dependen (mmHg). NEGATIF → transmural naik saat head-up.
double pbias_leg(double t){ double s = sin(deg2rad(tilt_angle(t))); return (s>0? -TILT_P_LEG*s : 0.0); }
double pbias_spl(double t){ double s = sin(deg2rad(tilt_angle(t))); return (s>0? -TILT_P_SPL*s : 0.0); }
double pbias_abv(double t){ double s = sin(deg2rad(tilt_angle(t))); return (s>0? -TILT_P_ABV*s : 0.0); }


static inline double tilt_bv_target(double t){
    double theta = deg2rad(tilt_angle(t));

    if(theta <= 0.0 || TILT_BV0 < 0.0) return TILT_BV0; // no tilt → tetap pada baseline

    double minutes = (t - TILT_START) / 60.0; 
	if(minutes < 0.0) minutes = 0.0;
    
	double dVmax = TILT_DV_MAX_BASE * sin(deg2rad(TILT_ALPHA_MAX)); // skala sin(αmax)
    double frac  = 1.0 - pow(0.9, minutes);                          // 0.9^(per menit)
    
	if(frac > 1.0) frac = 1.0; 
	if(frac < 0.0) frac = 0.0;
    
	return TILT_BV0 - dVmax * frac;
}

void setReflexes(int abr, int cpr){
    reflexesOn  = abr;
    vreflexesOn = cpr;
}
void CV_ichaa(double r_scale, double c_scale, double emax, double heart_rate, double paces)
{
	double dt;
	double dxdt[13];

    isave       = 1;

    // printf("Execute CV Ichaa\n");
    next_write = 0.0;
    fileopen();

    x[13] = 0.0;
    beat_counter = 0;

    initeqnvars_scale(r_scale, c_scale, emax);
	TILT_BV0 = bv;  // simpan baseline total blood volume
    hr    = heart_rate;
    sigHR = heart_rate;

    setupCoeffs();
    btconst();

    estimate(x);

    // const double t_stop = 500.;
    const double t_stop = 60./heart_rate * paces;

    while (x[13] <= t_stop)
    {
		ptht = pth;	
		dpthdt = 0.0;	

		// �з����� ���� 7�� ����� ������ ���� ����
		initvalves(x);  
		// xpsp �� ��� ; �����
		fixvolume(x);    // Inserted part for reflex system  
		// �ɹڵ����� ���� �����ð��� ���� dt ���
		// dt=6.*Tsystole(sigHR)/528.*0.5;
		dt=0.001;

		// Loss volume lambat (interstisial) — hanya saat ada tilt (θ>0)
		if (TILT_ENABLED && deg2rad(tilt_angle(x[13])) > 0.0) {
			double target_bv = tilt_bv_target(x[13]);
			if (target_bv > 0.0) bv = target_bv;
		}

		sanode(x,dt);
		// �̺й����� �����
		eqns(dxdt, (int) x[16], x);
		// �̺й����� Ǯ��
		rk4(x, dxdt, x[16], dt, x);
		// 
		x[13] += dt;
		x[16] += Cinc(dt);			
		x[14] = Cl((int) x[16]);	// �½ɽ� ���ö��̾�
		x[15] = Cr((int) x[16]);	// ��ɽ� ���ö��̾�
    }

    fileclose();
}


// RCPP Module for exporting functions and variables
RCPP_MODULE(circulation){
	Rcpp::function("CV_ichaa", &CV_ichaa);
	Rcpp::function("set_reflex_gate_beats", &set_reflex_gate_beats);
	Rcpp::function("set_ans_gains",         &set_ans_gains);
	Rcpp::function("set_ans_tones",         &set_ans_tones);
  	Rcpp::function("set_reflex_gate_beats", &set_reflex_gate_beats);
	Rcpp::function("set_tilt", &set_tilt);		
	Rcpp::function("set_reflex", &setReflexes);		
	
}