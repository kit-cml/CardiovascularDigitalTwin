#include "stdio.h"
#include "math.h"
#include <vector>
#include <string>
#include <fstream>
#define TRUE	1
#define FALSE	1
#define PI	3.141592
#define CNAPL	146
#define CNAD	142

int m_dialtype;
bool m_bharmonic;
int	m_pftia;
int	m_pft;		// �������� Ÿ�� (0; �Ʒ��κ���, ��������, ���κ���, ���, ����, �������)

int			m_harmonic;
int			m_i;
double		m_dt;
double		m_bcrf;
double		m_tm;
double		m_optm;
double		m_rstm;
double		m_crr;		// ���� ������ ������ ������ : ����ġ �
double		m_a;		// �������� amplitude
double		m_w;		// �������� ���ļ�
int			m_bpf;		// Na �������� ����

double		m_vic;		// ������ ��ü
double		m_vis, m_vis0;		// �����׳� ��ü
double		m_vpl;		// ������ ��ü
double		m_vd;		// ��������� : ������ 
double		m_mic[5];
double		m_mex[5];
double		m_mis[5];
double		m_mpl[5];
double		m_md[5];
double		m_cic;		// ������ ��� ������ �� ��
double		m_cis;		// ������ ��� ������ �� ��
// �ܹ��� ����
double		m_micp;		
double		m_miceq;
double		m_mplp;
double		m_mexeq;
double		m_misp;
double		m_d[5];		// ������ ������ �����
double		m_cd[5];	// ������ ���� �� �����
double		m_osmosis;	// ������
double		m_pisn;		// ������ �з�
double		m_qb;		// ������
double		m_qd;		// ����������
double		m_fa;		// ���ƿ����� �����
double		m_rv;		// ���� ��������
double*		m_pcdna;	// ������ Na �� �������� �����
int			m_pt;		// Na �������� ���� : ���κ���, �Ʒ�����, ����
FILE*		m_fp[20];	// ��������Ʈ��

double m_koa[5];			
double m_donan[5];		// ������ donnan equilibrium ratio
double m_ks[5];			// �������� ������ ������
double m_eqr[5];		// 
double	m_eis;			// ������ ź�����
double	m_la;			// ���� ?
double	m_lv;			// ���� ? 
double	m_pac;			// ���ʵ��� �з�
double	m_pvc;			// �������� �з�
double	m_kf;			// ������ ��ü ������
double	m_fr;			// water fraction ratio
int		m_bdregen;		// ������ ����ý����� �����ϴ��� �ʳ��� �� ����
double	m_outflow;	
double	m_inflow;

enum SOLUTES {ur=0, cr, na, k, hco3};
enum PROTYPE {dnin=0, linin, upin, cons, lin, zigzag};

void HD_solve();
double HD_cald(enum SOLUTES s, double qb, double qd, double koa);
void HD_ic();
double HD_saveic();
void HD_euler();
int HD_filewrite();
int HD_fileclose();
double HD_dvicdt();
double HD_dvisdt();
double HD_dvpldt();
double HD_dmicdt(SOLUTES s);
double HD_dmexdt(SOLUTES s);
double HD_dmddt(enum SOLUTES s);
double HD_cic();
double HD_cis();
double HD_fa();
double HD_rv();
double HD_oncis();
double HD_oncpl();
double HD_pis();
double HD_js(SOLUTES s);
void HD_inversealgorithm(double* pme, double* pcd);
double HD_qf();

//<================HD============================================================

#define N_PARAM       14
#define EPS     0.00001

#define	RWMOD			000644
#define MINTSTP			.003999999
#define	SYSTOLESEGS		528	/* # table segments during systole */
#define	TBLSEGS			792	/* 3/2 SYSTOLESEGS */
#define	TBLSEGSPLUS2	TBLSEGS+2

#define	xpl		x[0]		/* left heart pressure */
#define	xpa		x[1]		/* peripheral arterial pressure */
#define	xpup	x[2]		/* peripheral venous pressure */
#define	xpsp	x[3]		/* peripheral venous pressure */
#define	xpll1	x[4]		/* peripheral venous pressure */
#define	xpll2	x[5]		/* peripheral venous pressure */
#define	xpk		x[6]		/* peripheral venous pressure */
#define	xpab	x[7]		/* peripheral venous pressure */
#define	xpsup   x[8]		/* peripheral venous pressure */
#define	xpinf   x[9]		/* peripheral venous pressure */
#define	xpr		x[10]		/* right heart pressure */
#define	xpPa	x[11]		/* pulmonary arterial pressure */
#define	xpPv	x[12]		/* pulmonary venous pressure */
#define x_t      x[13]
#define xCl     x[14]
#define xCr     x[15]
#define	dpldt	dxdt[0]		/* left heart pressure */
#define	dpadt	dxdt[1]		/* peripheral arterial pressure */
#define	dpupdt  dxdt[2]		/* peripheral venous pressure */
#define	dpspdt  dxdt[3]		/* peripheral venous pressure */
#define	dpll1dt dxdt[4]		/* peripheral venous pressure */
#define	dpll2dt dxdt[5]		/* peripheral venous pressure */
#define	dpkdt   dxdt[6]		/* peripheral venous pressure */
#define	dpabdt  dxdt[7]		/* peripheral venous pressure */
#define	dpsupdt dxdt[8]		/* peripheral venous pressure */
#define	dpinfdt dxdt[9]		/* peripheral venous pressure */
#define	dprdt	dxdt[10]	/* right heart pressure */
#define	dpPadt	dxdt[11]	/* pulmonary arterial pressure */
#define	dpPvdt	dxdt[12]	/* pulmonary venous pressure */

/* The saved simulation values in parameter.c (structure cvstat) */
#define CURRENT         0
#define	NORMAL		1

#ifndef TRUE
#define FALSE		0
#define TRUE		1
#endif

#define	TIME		 0       /* type codes for getval(), setval(), etc*/
#define	FLOW		 1
#define	PRESSURE	 2
#define	VOLUME		 3
#define CAPACITANCE      4
#define CAPACITANCE_DIAS 5
#define CAPACITANCE_SYS  6
#define ZPVOLUME         7
#define RESISTANCE       8
#define HEARTRATE        9
#define ENDVAR  (-1)

#define RESISTOR 0 /* Device codes for user interface */
#define CAPACITOR 1
#define VARCAPACITOR 2
#define SYSTEMOR 3 /* This is a dummy component holding non-localizable vars */

#define DEPENDENT 0 /* variable types */
#define INDEPENDENT 1

#define LV              0      /* place codes for getval(), setval() */
#define SA              1
#define SV              2
#define RV              3
#define PA              4
#define PV              5
#define SC              6
#define PC              7
#define SYSTEM          8

#define LVl 9                /*corresponding flow lines */
#define SCl 10
#define SVl 11
#define RVl 12
#define PCl 13
#define PVl 14

#define	NVL0		50.      /* Normal SIMULATION parameter values */
#define	NVR0		50.
#define	NVA0		715.
#define	NVLL01		350.
#define	NVSP0		1300.
#define	NVUP0		650.0
#define	NVK0		150.0
#define	NVAB0		250.0  /* This value is experimental */
#define	NVSUP0		10.0   /* This value is experimental */
#define	NVINF0		75.0   /* This value is experimental */
#define	NVPA0		90.
#define	NVPV0		490.
#define	NBV			5700. //5700

#define	NRA			1.0
#define	NRUP		3.9  
#define	NRUP2		0.23   /* 0.23 From Reeve and Guyton QP101.P578 */
#define	NRSP    	3.0
#define	NRSP2    	0.17   /* 0.17 From Reeve and Guyton QP101.P578 */
#define	NRLL1	    3.6
#define	NRLL2	    0.3    /* From Reeve and Guyton QP101.P578 */
#define	NRLL3	    0.05
#define	NRK 	    8.2    /* 4.1 */
#define	NRK2 	    0.3    /* 0.3 */
#define	NRLLO   	0.01
#define	NRAB     	0.01   /* Need modification */
#define	NRSUP   	0.06   /* 0.06 From Reeve and Guyton QP101.P578 */
#define	NRINF   	0.015  /* 0.015 From Reeve and Guyton QP101.P578 */
#define	NRV		    0.010
#define	NRPV		0.08
#define	NRLI		0.010
#define	NRLO		0.006
#define	NRRO		0.003

#define	NCA			2.0
#define	NCLL1		20.0
#define	NCSP		55.0
#define	NCUP		8.0
#define	NCK 		5.0
#define	NCAB		25.0  /* This values have been determined from pressure-volume */
#define	NCSUP   	2.0   /* relationships of the abdominal, thoracic, and superior */
#define	NCINF   	15.0  /* vena cava used in previous simulations */
#define	NCPA		4.3
#define	NCPV		8.4
#define	NCLDIAS		10.0
#define	NCLSYS		0.4
#define	NCRDIAS		20.0
#define	NCRSYS		1.2

#define	NPTH		(-4.0)
#define NHR         72.0
#define dtw         0.004


#define PGROW -0.20
#define PSHRNK -0.25
#define FCOR 0.06666666         /* 1.0/15.0 */
#define SAFETY 0.5
#define ERRCON 6.0e-4

/* Inserted part for reflex system  */
#define SETPOINT 93 /* Set as close as possible to maintaining homeostasis. */
// #define Sgran (0.1) /* 500 millisecond granularity in signal history */
// #define Slength (300) /* for 60 * 0.5 = 30 seconds of data. */

#define Sgran (0.05) /* original 0.1 , 500 millisecond granularity in signal history */
// #define Sgran   (0.05)   // tetap 50 ms (kalau ini yang Anda mau)
#define S_MAX   (40.0)   // durasi IRF terpanjang yang dipakai di setupCoeffs
#define Slength ((int)(S_MAX / Sgran) + 2)  // => 802 elemen

#define A_TH_FRAC 0.333
// #define A_TH_FRAC 0.05
#define TAU_LEG   2.0      // [s] time constant pooling di kaki
#define TAU_SP    3.0      // [s] splanchnic
#define TAU_AB    3.0      // [s] abdomen
#define VMAX_LEG  1000.0   // [ml] max pooling
#define VMAX_SP   1500.0
#define VMAX_AB   650.0
#define VMAX_SHIFT 400.0   // ml, max plasma volume loss
#define PTH_MAX        2.0      // mmHg, amplitude |ΔPth| saat 75–85° (boleh 1–3)
#define VMAX85_PLASMA  700.0    // ml @85° (sesuai Heldt)
#define TAU_SHIFT      (4.6*60) // s  (≈4.6 menit)



// Tilt-table parameters
static double TILT_DT_ON    = 10.0;     // durasi transisi onset [s]
static double TILT_DT_RET   = 15.0;     // durasi transisi return [s]
static double TILT_TILT     = 120.0;    // lama head-up [s]
static double TILT_ALPHA_MAX = 70.0;    // sudut tilt [deg]
static double TILT_END = 145.0;

static double TILT_RHO_BLOOD   = 1060.0;  // kg/m^3
static double TILT_G           = 9.81;    // m/s^2
static double TILT_H_CAROTID_M = 0.30;    // m (jarak CS ke HIP arteri, kira-kira)

static double TILT_P_LEG = 40.0; // mmHg (legs)       → pooling cepat ~500 ml saat tegak
static double TILT_P_SPL = 7.0;  // mmHg (splanchnic) → bagian dari ~300 ml abdomen/pelvis
static double TILT_P_ABV = 5.0;  // mmHg (abdominal veins)
static double TILT_DV_MAX_BASE = 600.0;
static double TILT_BV0 = -1.0;

// Global tilt control
static int TILT_ENABLED = 0;    // 0 = off, 1 = on
static double TILT_START = 0.0; // waktu mulai tilt [s]

// Beat Control
static int REFLEX_GATE_BEATS = 20; 
static int beat_counter = 0;
static double next_write;

typedef char Boolean;
#define True	1
#define False	0

Boolean reflexesOn = 0;
Boolean vreflexesOn = 0;
Boolean fontanOn;
Boolean lbnpOn;
/* End of inserted part for reflex system  */

FILE *fp000;
FILE *fp_pressure;
FILE *fp_compliance;
FILE *fp_Q;
FILE *fp_resistance;
FILE *fp_volume;
FILE *fp_hr;
FILE *fp_pv;
FILE *fp_sv;


void MakeSimulator();
void initeqnvars();
void Dispatchdata();
void btconst();
void estimate();
int simulate();
void initvalves();
void sanode();
void eqns();
double vsearch();
int rkqc();
void rk4();
void Lbnp();
void NoLbnp();

double Vl0,Vr0,Va0,VPa0,VPv0,Vll01,Vsp0,Vup0,
       Vk0,Vab0,Vsup0,Vinf0,Vab,Vll1,Vsp,bv,pth,ptht,hr;
double Rv,RPv,Rli,Rlo,Rro,Rup,Rsp,Rll1,Rll2,Rsup,Rinf,Rk,dpthdt,Rsp2,Rab,Rk2,Rup2;
double Ca,CPa,CPv,Cldias,Crdias,Clsys,Crsys,Csup,Cinf,Ck,Cll1,Csp,Cup,Cab;
double sigHR,sigR,sigRup,sigRsp,sigRll1,sigRll2,sigRk,sigCl,sigCr,
       sigVll1,sigVup,sigVsp,sigVk,sigV,plbnp,carout;

static double k2oTsys,kr1,kl1,kr2,kl2;
static int DLI,DLO,DRI,DRO,DLLI,DRI1,DRISUP,DRIINF;
static double x[17];

double tbl_fctr,dtbl_fctr,bvfact,cvfact;
double qli,qlo,qup1,qup2,qsp1,qsp2,qk1,qk2,qll1,qll2,qsup,qinf,qab,qri,qro,qpv;
int isave=0,tbl_val[TBLSEGSPLUS2],dtbl_val[TBLSEGSPLUS2];

/* Inserted part for reflex system  */
static Boolean hrActive = True;
static Boolean cActive = True;
static Boolean rActive = True;
static Boolean vActive = True;
static double alphaGain = 9;
static double alphaVGain = 9;
static double betaGain = 9;
static double paraGain = 9;
static double aSetpoint = 95.0;
static double alphaTone = 0.0;
static double betaTone = 0;
static double paraTone = 0; /* baseline */

static double  Shist[Slength]; /* queue representing arterial b.p. */
static int top=0; /* head of the queue */

static Boolean hrActive2=True;
static Boolean cActive2=True;
static Boolean rActive2=True;
static Boolean vActive2=True;
static double alphaGain2 = 10.0;
static double betaGain2 = 10.0;
static double paraGain2 = 20.;
static double alphaTone2 = 0;
static double betaTone2 = 0;
static double paraTone2 = 0; /* baseline */

static double aSetpoint2 = 4.1;
static double Cra=31.0;
static double ktrans=0.0,VVVv;

static double Shist2[Slength]; /* queue representing arterial b.p. */
static int top2=0;
static int icounter=0;            /* head of the queue */
static double Rgain;
static double Vgain;
static double Hgain;
static double Rgain2;
static double Vgain2;

double leakage = 0.;				// �⹫�߰�

static int lbnpfirst=1;
/* End of inserted part for reflex system  */

double pres,currentTime=0.0;
double r2, v2; 
double lbnpdelp=10.,lbnptime=7.,t0lbnp,valp;
int ifovertime;
double pbias1, pbias2, pbias3, pbias4;
double s,s2,prevtime,presenttime;
double alphaResp, betaResp, paraResp, cvptest, cvp, alphaVResp, betaLResp, betaRResp; // alpharesp -> R, betaResp -> HR, paraResp -> HR, alphaVResp -> V, betaLResp -> Clsys, betaRResp -> Crsys

double StrokeVolume;	
double LVVMax;
double LVVMin;
double LVV;

void CRFparameter();
void Euler(double* y, double* dydx, double h, double* yout);
void CompToElast();
int  lineqs (double  A[][N_PARAM], double  B[]);
void Solve();
void initeqnvars();
void btconst();
void estimate(double x[]);
void initvalves(double x[]);
void sanode(double x[], double dt);
void eqns(double dxdt[], int i, double x[]);
void rk4(double y[],double dydx[],double x,double h,double yout[]);
void saveS(double signal);
void saveS2(double signal);
void scaleSignal(double scale);
void scaleSignal2(double scale);
double sumResponse(double coeffs[], int start, int end);
void mkRamp(double *coeffs, double start, double peak, double end, double area);
double sumResponse2(double coeffs[], int start, int end);
void mkRamp2(double *coeffs, double start, double peak, double end, double area);
void setupCoeffs(); /* Here we define the shapes of coefficient arrays */
void NoReflex();
void NoVReflex();
void Reflexes();
void VReflexes();
void fixvolume(double x[]);
double Cinc(double dt);
double Cr(int i);
double Cl(int i);
double dCrdt(int i);
double dCldt(int i);
double Tsystole(double hrate);
void fileopen();
void fileclose();

void HD_kimoo();
void HDCV_kimoo();
void CV_kimoo();
void initeqnvars_scale(double r_scale, double c_scale, double emax);
void initeqnvars_opt(double r, double c, double emax);

void set_reflex_gate_beats(int beats);

static std::vector<double> lin_interp(
const std::vector<double>& t_knots,
    const std::vector<double>& y_knots,
    const std::vector<double>& t_out);

static void write_resampled_csv_2hz(const std::string& path);

void set_ans_gains(double alpha, double alphaV, double beta, double para);

void set_ans_tones(double alphaToneIn, double betaToneIn,double paraToneIn,
                   double aSetpointIn, double aSetpoint2In);

void set_tilt(double tstart, double tdt_on, double tduration, double tdt_ret, double degree);
double tilt_angle(double t);
double deg2rad(double d);
double carotid_bias_mmHg(double t);
double pbias_leg(double t);
double pbias_spl(double t);
double pbias_abv(double t);
void setReflexes(int abr, int cpr);