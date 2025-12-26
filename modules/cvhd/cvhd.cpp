#include "cvhd.h"
#include <string.h>
#include <math.h>
#include <Rcpp.h>  // Rcpp header
using namespace Rcpp;
using namespace std;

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


// ====== NEW: ANS tunables (defaults preserve old behaviour) ======
static double G_ALPHA_R  = -0.05;   // alpha→R (Reflexes)
static double G_ALPHA_V  = 31.0;    // alpha→V (Reflexes)
static double G_BETA_HR  = 11.0;    // beta→HR
static double G_BETA_L   = 0.007;   // beta→Clsys
static double G_BETA_R   = 0.022;   // beta→Crsys
static double G_PARA_HR  = 11.0;    // para→HR
// Cardiopulmonary (VReflexes)
static double G2_ALPHA_R = 0.05;    // alpha→R (VReflexes)
static double G2_ALPHA_V = 100.0;   // alpha→V (VReflexes)

// ====== NEW: reflex gating by beats ======
static int REFLEX_GATE_BEATS = 20;  // aktif setelah beat ke-20
static int beat_counter = 0;

// Tilt-table parameters
static double TILT_DT_ON    = 10.0;     // durasi transisi onset [s]
static double TILT_DT_RET   = 15.0;     // durasi transisi return [s]
static double TILT_TILT     = 120.0;    // lama head-up [s]
static double TILT_ALPHA_MAX = 70.0;    // sudut tilt [deg]
static double TILT_END = 145.0;

// Global tilt control
static int TILT_ENABLED = 0;    // 0 = off, 1 = on
static double TILT_START = 0.0; // waktu mulai tilt [s]


// === Effective hydrostatic heights h_eff (meter) ===
// Rumus: h_eff = 0.5 * (vertical_length_cm / 100.0)
static const double H_LEG    = 0.5 * (106.0 / 100.0);   // +0.53 m
static const double H_SPLAN  = 0.5 * (10.0  / 100.0);   // +0.05 m
static const double H_ABD    = 0.5 * (14.5  / 100.0);   // +0.0725 m
static const double H_IVC    = -0.5 * (6.0   / 100.0);   // +0.03 m

static const double H_UP_A   = -0.5 * (20.0  / 100.0);  // −0.10 m (upper arteries)
static const double H_UP_V   = -0.5 * (20.0  / 100.0);  // −0.10 m (upper veins)
static const double H_SVC    = -0.5 * (4.5   / 100.0);  // −0.0225 m (SVC)
static const double H_AO_ABD =  0.5 * (14.5  / 100.0);  // +0.0725 m (abdominal aorta)

// plasma volume RC model
static double Vmax0 = 700.0;        // ml @85°
static double tau_plasma = 276.0;   // s (≈4.6 min)
static double Vplasma_loss = 0.0;   // ml saat ini
static double last_update_time = 0; // untuk update dt

// intrathoracic pressure baseline
static double Pth0 = 0.0;
static double dPth_max = 3.5; // mmHg drop at 90°
static double ptht_prev = 0.0;
static double D_PTH_MAX = 3.5;

// ===== Beat-wise buffers for resampling output =====
static std::vector<double> g_bt_t;    // time of beat (s)
static std::vector<double> g_bt_abp;  // cycle-averaged ABP (mmHg)
static std::vector<double> g_bt_cvp;  // cycle-averaged CVP (mmHg)
static std::vector<double> g_bt_sv;   // stroke volume per beat (mL)
static std::vector<double> g_bt_hr;   // heart rate per beat (bpm)
static double g_last_beat_time = NAN; // for RR calculation

static double next_write;
const double dt_fix = 0.001;  

// Set ANS gains
void set_ans_gains(double alphaR, double alphaV,
                   double betaHR, double betaL, double betaR, double paraHR,
                   double alphaR2, double alphaV2) {
  G_ALPHA_R  = alphaR;
  G_ALPHA_V  = alphaV;
  G_BETA_HR  = betaHR;
  G_BETA_L   = betaL;
  G_BETA_R   = betaR;
  G_PARA_HR  = paraHR;
  G2_ALPHA_R = alphaR2;
  G2_ALPHA_V = alphaV2;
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

// Delayed reflex beats
void set_reflex_gate_beats(int beats) {
  if (beats < 0) beats = 0;
  REFLEX_GATE_BEATS = beats;
}

// Change to radian
inline double deg2rad(double d){ return d * M_PI / 180.0; }
static inline double sin_deg(double d){ return sin(deg2rad(d)); }

void set_tilt(double tstart, double tdt_on, double tduration, double tdt_ret, double degree) {
    TILT_START = tstart;
    TILT_ENABLED = 1;
    Vplasma_loss = 0.0;
    last_update_time = tstart;
	TILT_DT_ON = tdt_on;
	TILT_DT_RET = tdt_ret;
	TILT_TILT = tduration;
	TILT_END = tstart + tdt_on + tduration + tdt_ret;
	TILT_ALPHA_MAX = degree;
}

// Tilt angle dengan Δt_on ≠ Δt_ret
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

// Compute Hydrostatic Bias
double hydrostatic_bias(double h_eff, double alpha_deg){
    double rho = 1050.0;     // kg/m^3
    double g   = 9.81;
    double Pa2mmHg = 1.0/133.322;
    return rho * g * h_eff * sin(deg2rad(alpha_deg)) * Pa2mmHg;
}

// Plasma Volume
void update_plasma_volume(double t, double dt) {
    if (dt <= 0) return; // aman
    double alpha   = tilt_angle(t);
    double Vtarget = (alpha <= 0.0) ? 0.0
                    : Vmax0 * (sin(deg2rad(alpha)) / sin(deg2rad(85.0)));

    double k = 1.0 - exp(-dt / tau_plasma);   // 0..1
    Vplasma_loss += (Vtarget - Vplasma_loss) * k;
}



double dPth_from_tilt(double t)
{
    if (!TILT_ENABLED) return 0.0;
    if (t < TILT_START) return 0.0;

    double alpha_deg = tilt_angle(t);   // 0..TILT_ALPHA_MAX
    // negatif saat head-up (sesuai penurunan P_th intratorakal)
    return - PTH_MAX * sin_deg(alpha_deg);
}


// double dPth_from_tilt(double t)
// {
//     if (!TILT_ENABLED) return 0.0;
//     if (t < TILT_START) return 0.0;

//     double t0 = TILT_START;
//     double Pmax = 2.0;   // [mmHg], amplitudo maksimum perubahan intrathoracic pressure
//                          // (Heldt pakai kisaran 1–3 mmHg)

//     // Onset tilt (ramp-up)
//     if (t <= t0 + TILT_DT_ON) {
//         return Pmax * 0.5 * (1 - cos(M_PI * (t - t0) / TILT_DT_ON));
//     }
//     // Hold phase (tetap pada nilai maksimum)
//     if (t <= t0 + TILT_DT_ON + TILT_TILT) {
//         return Pmax;
//     }
//     // Return (ramp-down)
//     if (t <= t0 + TILT_DT_ON + TILT_TILT + TILT_DT_RET) {
//         double t_rel = t - (t0 + TILT_DT_ON + TILT_TILT);
//         return Pmax * 0.5 * (1 + cos(M_PI * t_rel / TILT_DT_RET));
//     }

//     return 0.0;
// }


// ====== RC plasma-shift (Heldt) ======
static inline void heldt_plasma_RC(double t,
                                   double& Vloss,   // [ml] cumulative interstitial volume
                                   double& Qloss)   // [ml/s] transcapillary leakage ( + keluar intravascular )
{
    Vloss = 0.0; Qloss = 0.0;

    if (!TILT_ENABLED || t < TILT_START) return;

    const double t0     = TILT_START;
    const double Dt_on  = TILT_DT_ON;
    const double T_hold = TILT_TILT;
    const double Dt_ret = TILT_DT_RET;

    const double tau    = (TAU_SHIFT > 0.0 ? TAU_SHIFT : 4.6*60.0);
    const double VMAX85 = (VMAX85_PLASMA > 0.0 ? VMAX85_PLASMA : 700.0);

    // Skala Vmax ~ sin(alpha_max)
    const double Vmax   = VMAX85 * ( sin_deg(TILT_ALPHA_MAX) / sin_deg(85.0) );

    const double tI_end   = t0 + Dt_on;
    const double tII_end  = tI_end + T_hold;
    const double tIII_end = tII_end + Dt_ret;

    if (t <= tI_end) {
        // Region I (onset)
        double tt = t - t0;
        Qloss = (Vmax / Dt_on) * (1.0 - exp(-tt/tau));
        Vloss = Vmax * ( (tt/Dt_on) - (tau/Dt_on)*(1.0 - exp(-tt/tau)) );
    }
    else if (t <= tII_end) {
        // Region II (hold)
        double tt = t - tI_end;
        Qloss = (Vmax / Dt_on) * (1.0 - exp(-Dt_on/tau)) * exp(-tt/tau);
        Vloss = Vmax * ( 1.0 - (tau/Dt_on)*(1.0 - exp(-Dt_on/tau)) * exp(-tt/tau) );
    }
    else if (t <= tIII_end) {
        // Region III (return)
        double tt = t - tII_end;
        // bentuk adaptasi utk Dt_ret ≠ Dt_on, tetap smooth
        Qloss = (Vmax / Dt_ret) * ( 1.0 + (1.0 - exp(-Dt_on/tau)) * exp(-T_hold/tau) ) * exp(-tt/tau)
                - (Vmax / Dt_ret);
        Vloss = Vmax * ( 1.0 - (tt + Dt_on + T_hold)/Dt_ret )
              - Vmax * (tau/Dt_ret) * (1.0 - exp(-Dt_on/tau)) * exp(-T_hold/tau)
              + Vmax * (tau/Dt_ret) * ( 1.0 + (1.0 - exp(-Dt_on/tau))*exp(-T_hold/tau) ) * (1.0 - exp(-tt/tau));
    }
    else {
        // Region IV (recovery)
        double tt = t - tIII_end;
        double K  = (1.0 - exp(-Dt_on/tau)) * (1.0 - exp(-(T_hold+Dt_ret)/tau));
        Qloss = - (Vmax / Dt_on) * K * exp(-tt/tau);
        Vloss =   (Vmax * tau / Dt_on) * K * exp(-tt/tau);
    }
}

// ====== Bobot hidrostatik (head positif saja) ======
static inline void head_weights(double t, double& wL, double& wS, double& wA)
{
    double a = tilt_angle(t);
    auto Ph = [&](double h_eff)->double{
        double p = hydrostatic_bias(h_eff, a); // mmHg
        return (p > 0.0 ? p : 0.0);
    };
    double HL = Ph(H_LEG);
    double HS = Ph(H_SPLAN);
    double HA = Ph(H_ABD);
    double Hsum = HL + HS + HA;
    if (Hsum < 1e-12) { wL=wS=wA=0.0; return; }
    wL = HL/Hsum; wS = HS/Hsum; wA = HA/Hsum;
}

string return_hello(string name){
  return "hello " + name;
}

// void CV_ichaa(double r_scale, double c_scale, double emax, double heart_rate, double paces){
// 	int i,i1,i2,i3,i4,ifcontinue,iplbnp,gainno, j;
// 	char buf[256];
// 	double Rgainmax, Rgainmin,Vgainmax,Vgainmin;
// 	double Rgainmax2, Rgainmin2,Vgainmax2,Vgainmin2;
// 	double Vvold;
// 	int failures=0, ifused;
// 	double xcee=1000./3600.*100.0;
// 	double ticks = 10;
// 	double dxdt[13]; /* dx/dt[], evaluated by "eqns" */
// 	double dt;

//     reflexesOn=1;
//     vreflexesOn=0;
//     isave=1;
// /* =========================== Parameter setting Normal ========================================== */
// 	printf("Execute CV Ichaa\n");
// 	next_write = 0.0;
// 	fileopen();
// 	x[13] = 0.;
// 	beat_counter = 0;                           
// 	// �ʱ��Ķ���� ����
// 	initeqnvars_scale(r_scale, c_scale, emax);
// 	// initeqnvars_opt(r_scale, c_scale,emax);
// 	hr = heart_rate;
// 	sigHR = heart_rate;
// 	// ANS ���� ��� aCoeff[], bCoeff[], pCoeff[]�� ����

// 	setupCoeffs(); 
// 	// �¿�ɽ� ���� �ð��� ���ö��̾� ��ȭ ���(�ɽ�Ȯ��� - �ɽǼ����) 
// 	btconst();
// 	// �Ķ���� estimation �ʱ� �з°��
// 	ptht      = pth;
// 	ptht_prev = pth;

// 	estimate(x);
// 	long kimoo = 0;
// 	double simtime = paces * 60./heart_rate;
// 	g_bt_t.clear(); g_bt_abp.clear(); g_bt_cvp.clear(); g_bt_sv.clear(); g_bt_hr.clear();
// 	g_last_beat_time = NAN;

// 	while(x[13]<= 500)   // second
// 	{
		
// 		dt = 0.001;
// 		//ptht = -5 + sin(x[13]*0.4*3.14159);			// �䰭�з�
// 		//dpthdt = cos(x[13]*0.4*3.14159)*0.4*3.14159;// �䰭�зº�ȭ��
// 		// ptht = pth;	
// 		// dpthdt = 0.0;	


// 		// sudut tilt saat ini
// 		double a = tilt_angle(x[13]);

// 		// baseline pth dari init (boleh Anda modifikasi kalau ingin respirasi: pth + A*sin(ω*t))
// 		double pth_baseline = pth;

// 		// total intrathoracic pressure yang dipakai persamaan
// 		double ptht_new = pth_baseline + dPth_from_tilt(a);

// 		// turunan waktu (dipakai di eqns)
// 		dpthdt = (ptht_new - ptht_prev) / dt;
// 		// commit
// 		ptht = ptht_new;
// 		ptht_prev = ptht_new;


// 		update_plasma_volume(x[13], dt);
// 		bv = NBV;

// 		// bobot proporsional head hidrostatik saat ini (pakai h_eff dari tabel)
// 		// double a    = tilt_angle(x[13]);
// 		double PhL  = hydrostatic_bias(H_LEG,   a);
// 		double PhS  = hydrostatic_bias(H_SPLAN, a);
// 		double PhA  = hydrostatic_bias(H_ABD,   a);

// 		double HL = PhL > 0 ? PhL : 0, HS = PhS > 0 ? PhS : 0, HA = PhA > 0 ? PhA : 0;
// 		double Hsum = HL + HS + HA;
// 		double wL=0, wS=0, wA=0;
// 		if (Hsum > 0) { wL = HL/Hsum; wS = HS/Hsum; wA = HA/Hsum; }

// 		// terapkan ke unstressed venous volumes efektif
// 		// sigVll1 = fmax(0.0, Vll01 - wL * Vplasma_loss); // legs
// 		// sigVsp  = fmax(0.0, Vsp0  - wS * Vplasma_loss); // splanchnic
// 		sigVll1 = std::max(0.0, Vll01 - wL * Vplasma_loss);
// 		sigVsp  = std::max(0.0, Vsp0  - wS * Vplasma_loss);
// 		// sigVk   = std::max(0.0, Vk0   - 0.0 * Vplasma_loss); // biasanya kecil/abaikan
// 		// sigVup  = std::max(0.0, Vup0  - wA * Vplasma_loss * 0.0); // upper ≈ tidak dependent

		
// 		// �з����� ���� 7�� ����� ������ ���� ����
// 		initvalves(x);  
// 		// xpsp �� ��� ; �����
// 		fixvolume(x);    // Inserted part for reflex system  
// 		// �ɹڵ����� ���� �����ð��� ���� dt ���
// 		//dt = 6.*Tsystole(sigHR)/528.*0.5;
		
// 		// printf("dt %f\n", dt);
// 		// dt = 0.01;
// 		// printf("dt = %f\n", dt);
// 		sanode(x,dt);
// 		// �̺й����� �����
// 		eqns(dxdt, (int) x[16], x);
// 		// �̺й����� Ǯ��
// 		rk4(x, dxdt, x[16], dt, x);
// 		// 
// 		x[13] += dt;
// 		x[16] += Cinc(dt);			
// 		x[14] = Cl((int) x[16]);	// �½ɽ� ���ö��̾�
// 		x[15] = Cr((int) x[16]);	// ��ɽ� ���ö��̾�
		

// 		// if(kimoo%5000==0) printf("CV: Time: %lf\n", x[13]);
// 		// if(kimoo % (4*8) == 1) printf("CV: Time: %lf\n", x[13]);

// 	}
// 	fileclose();
// 	// write_resampled_csv_2hz("resample_pressure.csv");
// }

// v2 without spike in the first
// void CV_ichaa(double r_scale, double c_scale, double emax, double heart_rate, double paces)
// {
//     // --- setup standar ---
//     reflexesOn = 1;
//     vreflexesOn = 0;
//     isave = 1;

//     printf("Execute CV Ichaa\n");
//     next_write = 0.0;
//     fileopen();

//     x[13] = 0.0;
//     beat_counter = 0;

//     initeqnvars_scale(r_scale, c_scale, emax);
//     hr    = heart_rate;
//     sigHR = heart_rate;

//     setupCoeffs();
//     btconst();

//     ptht      = pth;
//     ptht_prev = pth;

//     estimate(x);

//     g_bt_t.clear(); g_bt_abp.clear(); g_bt_cvp.clear(); g_bt_sv.clear(); g_bt_hr.clear();
//     g_last_beat_time = NAN;

//     const double t_stop = 500.0;          // s
//         // s

//     while (x[13] <= t_stop)
//     {
//         double dt = dt_fix;

//         // ===== Tilt & intrathoracic pressure =====
//         double a_tilt = tilt_angle(x[13]);
//         double pth_baseline = pth;
//         double ptht_new = pth_baseline + dPth_from_tilt(x[13]);

//         dpthdt    = (ptht_new - ptht_prev) / dt;
//         ptht      = ptht_new;
//         ptht_prev = ptht_new;

//         // ===== Plasma volume loss (RC) =====
//         update_plasma_volume(x[13], dt);

//         // Hindari double-count: total darah tetap
//         bv = NBV;

//         // ===== Distribusi loss hanya lewat unstressed venous volumes =====
//         // Bobot berdasarkan besar head hidrostatik positif (pooling di bawah jantung)
//         double PhL = hydrostatic_bias(H_LEG,   a_tilt);
//         double PhS = hydrostatic_bias(H_SPLAN, a_tilt);
//         double PhA = hydrostatic_bias(H_ABD,   a_tilt);

//         double HL = (PhL > 0.0) ? PhL : 0.0;
//         double HS = (PhS > 0.0) ? PhS : 0.0;
//         double HA = (PhA > 0.0) ? PhA : 0.0;
//         double Hsum = HL + HS + HA;

//         double wL=0.0, wS=0.0, wA=0.0;
//         if (Hsum > 1e-9) { wL = HL/Hsum; wS = HS/Hsum; wA = HA/Hsum; }

//         // Terjemahkan plasma loss sebagai berkurangnya unstressed volumes (bukan bv)
//         sigVll1 = std::max(0.0, Vll01 - wL * Vplasma_loss);  // Legs
//         sigVsp  = std::max(0.0, Vsp0  - wS * Vplasma_loss);  // Splanchnic
//         // Upper & kidney biasanya tidak dominan utk pooling tilt
//         sigVup  = Vup0;                                      // biarkan tetap
//         sigVk   = Vk0;

//         // ===== Rangkaian solver standar =====
//         initvalves(x);       // set DLI/DLO/…
//         fixvolume(x);        // jaga konservasi volume via node splanchnic (seperti kode kamu)

//         sanode(x, dt);       // baroreflex kernel (pakai gating beats di tempatmu)
//         double dxdt_loc[13];
//         eqns(dxdt_loc, (int)x[16], x);
//         rk4(x, dxdt_loc, x[16], dt, x);

//         x[13] += dt;
//         x[16] += Cinc(dt);
//         x[14]  = Cl((int)x[16]);
//         x[15]  = Cr((int)x[16]);
//     }

//     fileclose();
//     // write_resampled_csv_2hz("resample_pressure.csv");
// }
void CV_ichaa(double r_scale, double c_scale, double emax, double heart_rate, double paces)
{
    reflexesOn  = 1;
    vreflexesOn = 0;
    isave       = 1;

    printf("Execute CV Ichaa\n");
    next_write = 0.0;
    fileopen();

    x[13] = 0.0;
    beat_counter = 0;

    initeqnvars_scale(r_scale, c_scale, emax);
    hr    = heart_rate;
    sigHR = heart_rate;

    setupCoeffs();
    btconst();

    ptht      = pth;
    ptht_prev = pth;

    estimate(x);

    g_bt_t.clear(); g_bt_abp.clear(); g_bt_cvp.clear(); g_bt_sv.clear(); g_bt_hr.clear();
    g_last_beat_time = NAN;

    const double t_stop = 500.0;

    while (x[13] <= t_stop)
    {
        const double dt = dt_fix;

        // ===== Tilt & intrathoracic pressure (berbasis sudut, NEGATIF saat head-up) =====
        double pth_new = pth + dPth_from_tilt(x[13]); // mmHg
        dpthdt    = (pth_new - ptht_prev)/dt;
        ptht      = pth_new;
        ptht_prev = pth_new;

        // ===== Solver standar =====
        initvalves(x);
        fixvolume(x);    // tetap

        sanode(x, dt);
        double dxdt_loc[13];
        eqns(dxdt_loc, (int)x[16], x);
        rk4(x, dxdt_loc, x[16], dt, x);

        x[13] += dt;
        x[16] += Cinc(dt);
        x[14]  = Cl((int)x[16]);
        x[15]  = Cr((int)x[16]);
    }

    fileclose();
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

void initeqnvars_opt(double r, double c, double emax)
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
    // Rlo  = NRLO;			// Lv out
	Rlo  = r;			// Lv out
    Rup  = NRUP;			// uppper
    Rup2 = NRUP2;		// upper
    Rsp  = NRSP;			// Splanchnic1
    Rsp2 = NRSP2;		// Splachnic2
    Rll1 = NRLL1;		// Legs1
    Rll2 = NRLL2;		// Legs2
    Rk   = NRK;			// Kidney1
    Rk2  = NRK2;			// Kidney2
    Rsup = NRSUP;		// SVC
    Rinf = NRINF;		// IVC
    Rab  = NRAB;			// AVC
    Rro  = NRRO;			// RV out
	double sumR = RPv+Rli+Rlo+Rup+Rup2+Rsp+Rsp2+Rll1+Rll2+Rk+Rk2+Rsup+Rinf+Rab+Rv+Rro;    

	// 12�� ���ö��̾�
    // Ca  	= NCA;			// artery
    Ca  	= c;			// artery
    Cll1 	= NCLL1;			// legs
    Csp 	= NCSP;			// Splanchnic
    Cup 	= NCUP;			// Upper body
    Ck 		= NCK;				// Kidney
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

// RCPP Module for exporting functions and variables
RCPP_MODULE(circulation){
	Rcpp::function("return_hello", &return_hello);
	Rcpp::function("CV_ichaa", &CV_ichaa);

	Rcpp::function("set_ans_gains",         &set_ans_gains);
	Rcpp::function("set_ans_tones",         &set_ans_tones);
  	Rcpp::function("set_reflex_gate_beats", &set_reflex_gate_beats);
	Rcpp::function("set_tilt", &set_tilt);		

}

void HD_kimoo()
{
	m_dt = 1./60.;
	// �ڵ��� ����
	m_bdregen = 0;	// ������ ���
	m_harmonic = 0;	// �ڵ���
	m_outflow = 0.;	// 
	m_inflow = 0.;	//
	m_bcrf = 1;		// crf �Ķ���� ���� ����
	m_bpf = 0;		// ������ ��Ÿ�� ���� (����, �������ϸ�, IA �������ϸ�)
	m_pft = upin;	// �������� Ÿ�� (0; ���κ���, ��������, �Ʒ�����, ���, ����, �������)

	if(m_bpf==2){	// inverse �˰��������� ���� ������ Profiled hemodialysis �����ϰ��
		HD_solve();	// inverse algorithm�� ���� �ùķ��̼�
		m_bpf = 1;
	}
	HD_solve();
}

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

    reflexesOn=0;
    vreflexesOn=0;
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
	while(x[13]<=10.)   // second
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
		//dt = 6.*Tsystole(sigHR)/528.*0.5;
		dt = 0.001;
		// printf("dt %f\n", dt);
		// dt = 0.01;
		// printf("dt = %f\n", dt);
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
		// if(kimoo%5000==0) printf("CV: Time: %lf\n", x[13]);
	}
	// printf("CV kimoo func");
	fileclose();
}

void HDCV_kimoo()
{
//=====HD=====================
	m_dt = 1./60.;	// 1�� 
	m_bdregen = 0;	// ������ ���
	m_harmonic = 0;	// �ڵ���
	m_outflow = 0.;	// 
	m_inflow = 0.;	//

	m_bpf = 2;		// ������ ��Ÿ�� ���� (����, �������ϸ�, IA �������ϸ�)
	m_pft = dnin;	// �������� Ÿ�� (0; ���κ���, ��������, �Ʒ�����, ���, ����, �������)
	m_bcrf = 1;		// crf �Ķ���� ����
    reflexesOn=1;
    vreflexesOn=1;

	if(m_bpf==2){	// inverse �˰��������� ���� ������ Profiled hemodialysis �����ϰ��
		HD_solve();	// inverse algorithm�� ���� �ùķ��̼�
		m_bpf = 1;
	}
	HD_ic();		// �ʱⰪ �� �Ķ���� ����
	HD_saveic();	// �ʱⰪ (0��) ���� ����
	m_i = 0;

//=====CV=====================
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
	

    isave=1;
/* =========================== Parameter setting Normal ========================================== */
	fileopen();
	x[13] = 0.;
	
	initeqnvars();
	setupCoeffs();  // Inserted part for reflex system  
	btconst();
	estimate(x);
	
	long cnt = 0;
	for(m_tm=0.; m_tm<m_optm+m_rstm; m_tm+=m_dt)			// solve
	{
	//=====HD=====================		
		if(m_bpf==1 && m_tm<m_optm)
			m_cd[na] =	m_pcdna[m_i];
		
		if(m_bpf==2){
			HD_inversealgorithm(&m_mex[na], &m_cd[na]);					// Inverse algorithm : Cd(t) ���
			fprintf(m_fp[5], "%f\t%f\t%f\n", m_tm, m_mex[na]/(m_vis+m_vpl), m_cd[na]);
			m_pcdna[m_i] = m_cd[na];	// inversealgorithm���� ���� ������ Na �� ��������
			m_mex[na] = m_mex[na] - HD_dmexdt(na)*m_dt;
			m_mpl[na] = m_mex[na]/(1.+(m_vis/m_vpl)*(m_donan[na]/m_fr));
			m_mis[na] = m_mex[na] - m_mpl[na];
		}
		else 
			HD_filewrite();	// ���� ������ �� ����
		HD_euler();		// ��ġ���
		m_i++;
	//=====CV=====================
		
		//bv = bv - (m_fa-m_rv)*1000. * m_dt;	// ���׺����� ��ȭ (Fa, Rv ����)
		
		while(x[13] < m_tm*60.){	// CV ���, ���Ͼ���
			//ptht = -5 + sin(x[13]*0.4*3.14159);			// �䰭�з�
			//dpthdt = cos(x[13]*0.4*3.14159)*0.4*3.14159;// �䰭�зº�ȭ��
			ptht = pth;	
			dpthdt = 0.0;	
			initvalves(x);   
			fixvolume(x);    // Inserted part for reflex system  
			dt=6.*Tsystole(sigHR)/528.*1.0;
			//dt=6.*Tsystole(sigHR)/528.*0.5;
			
			//leakage = (HD_qf()*1000.*dt/60.);
			//sigVup = sigVup - leakage;	// UF�� ���� ���׺����� ��ȭ	
			//bv = bv - leakage;
			bv = m_vpl*1000.;
			
			sanode(x,dt);
			eqns(dxdt, (int) x[16], x);
			rk4(x, dxdt, x[16], dt, x);
			x[13] += dt;
			x[16] += Cinc(dt);
			x[14] = Cl((int) x[16]);
			x[15] = Cr((int) x[16]);
			cnt++;
			if(cnt%30000==0) printf("CV: Time: %lf\n", x[13]/60.);
		}
		if(m_i%300 == 0) printf("HD : count:%d��, Time:%f��, optm:%f��, rstm:%f��\n", 
			m_i, m_tm, m_optm, m_rstm);
	}
	printf("======================================================================\nHemodialysis simulation has been finished\n");
	HD_fileclose();
	fileclose();
}

void HD_solve()
{
	HD_ic();			// �ʱⰪ �� �Ķ���� ����
	HD_saveic();		// �ʱⰪ (0��) ���� ����
	m_i=0;
	for(m_tm=0.; m_tm<m_optm+m_rstm; m_tm+=m_dt)			// solve
	{
		if(m_bpf==1 && m_tm<m_optm)
			m_cd[na] =	m_pcdna[m_i];
		if(m_bpf==2){
			HD_inversealgorithm(&m_mex[na], &m_cd[na]);					// Inverse algorithm : Cd(t) ���
			fprintf(m_fp[5], "%f\t%f\t%f\n", m_tm, m_mex[na]/(m_vis+m_vpl), m_cd[na]);
			m_pcdna[m_i] = m_cd[na];	// inversealgorithm���� ���� ������ Na �� ��������
			m_mex[na] = m_mex[na] - HD_dmexdt(na)*m_dt;
			m_mpl[na] = m_mex[na]/(1.+(m_vis/m_vpl)*(m_donan[na]/m_fr));
			m_mis[na] = m_mex[na] - m_mpl[na];
		}
		else 
			HD_filewrite();	// ���� ������ �� ����

		HD_euler();		// ��ġ���

		if(m_i%3000 == 0) printf("count:%d��, Time:%f��, optm:%f��, rstm:%f��\n", m_i, m_tm, m_optm, m_rstm);
		m_i++;
	}
	printf("======================================================================\nHemodialysis simulation has been finished\n");
	HD_fileclose();
}

void HD_ic()
{
	m_optm = 240.;	// �����ð� (min)
	if(m_bpf==2)	m_rstm = 0.;
	else m_rstm = 60.;	// ������ �����ð� (min)
	m_tm = 0.;

	// ������ �Ķ���� ����
	m_koa[ur] = 0.967;		// L/min
	m_koa[cr] = 0.967;
	m_koa[k] = 0.967;
	m_koa[na] = 0.967;
	m_koa[hco3] = 0.967;
	// cation:0.95; anion:1.05
	m_donan[ur] = 1.0;
	m_donan[cr] = 1.0;
	m_donan[k] = 0.95;
	m_donan[na] = 0.95;
	m_donan[hco3] = 1.05;
	// ������ �����������
	m_ks[ur] = 0.77;	// L/min
	m_ks[cr] = 0.77;
	m_ks[k] = 0.01;
	m_ks[na] = 0.1;
	m_ks[hco3] = 0.2;
	// ������ ���������
	m_kf = 0.24;	//(��������)
	//m_kf = 0.9;	
	// �������������� �������
	m_eqr[ur] = 1.0;
	m_eqr[cr] = 1.0;
	m_eqr[k] = 28.2;
	m_eqr[na] = 0.0704;
	m_eqr[hco3] = 0.4;
	
	m_eis = 2.45; // �������� ź��	mmHg/L
	m_la = 0.03;	// ���ʵ��� ������  L/mmHg/min
	//m_la = 0.0003;	// ���ʵ��� ������(��������)
	m_lv = 0.186;	// �������� ������	L/mmHg/min
	//m_lv = 0.00186;	// �������� ������(��������)
	m_pac = 35.;	// ���ʵ��ƾ�
	m_pvc = 15.;	// �������ƾ�
	//m_fr = 1.0;	// plasma water fraction
	m_fr = 0.94;	// plasma water fraction
	// Technical Parameters
	m_crr = 0.;	// ������ ����� ������ ������

	if(m_bpf==2){	// prescribed PHD or Inverse algorithm�� ���� PHD
		int pcdna_size = (int) m_optm/m_dt;
		m_pcdna =	new double [pcdna_size];
	}
	// Physical Parameters
	m_qb =		0.3;	// L/min
	m_qd =		0.5;	// L/min

	// Concentrations in the Dialysate
	m_cd[ur] =	0.;			// mmol/L
	m_cd[cr] =	0.;			// mmol/L
	if(m_bpf==1)
		m_cd[na] =	m_pcdna[0];
	else
		m_cd[na] =	CNAD;		// mmol/L

	m_cd[k] =	5.5;		// mmol/L
	m_cd[hco3] =18;			// mmol/L
	
	m_cic = m_cis = 320.8;	// mmol/L
	m_osmosis =		0.93;
	
	// Initial Conditions	
	m_vpl =	5.7;
	if(m_bcrf)	m_vpl += (97./1000.);				// CRF patient
	m_vic =	25.3;
	m_vis = 10.;
	m_vis0 = m_vis;
	
	m_vd = 20;		// ������ ����ý����� ��� ������ ����
	
	// Proteins mass
	m_micp =	4. * m_vic;		// mmol
	m_misp =	0.185 * m_vis;	// mmol
	m_mplp =	1. * m_vpl;		// mmol
	
	// fa �� rv �� �������� pisn �� ����.
	m_pisn =	(m_la*(m_pac -HD_oncpl() + HD_oncis()) -m_lv*(-m_pvc -HD_oncis() +HD_oncpl())) /(m_la+m_lv);	// mmHg
	//m_pisn =	-5.97;			// ��������
	
	// Initial Conditions	
	m_mpl[ur] =		13./40.*m_vpl;		// mmol
	m_mis[ur] =		(m_mpl[ur]/m_vpl)*(m_donan[ur]/m_fr)*m_vis;		// mmol
	m_mex[ur] =		m_mpl[ur]+m_mis[ur];		// mmol
	m_mic[ur] =		m_eqr[ur] * 13./40.	* m_vic;				// mmol
	m_md[ur] =		0.;

	m_mpl[cr] =		5.*m_vpl;		// mmol
	m_mis[cr] =		(m_mpl[cr]/m_vpl)*(m_donan[cr]/m_fr)*m_vis;		// mmol
	m_mex[cr] =		m_mpl[cr]+m_mis[cr];		// mmol
	m_mic[cr] =		m_eqr[cr] * 5. 	* m_vic;				// mmol
	m_md[cr] =		0.;

	m_mpl[na] =		CNAPL*m_vpl;		// mEq
	m_mis[na] =		(m_mpl[na]/m_vpl)*(m_donan[na]/m_fr)*m_vis;		// mmol
	m_mex[na] =		m_mpl[na]+m_mis[na];		// mmol
	m_mic[na] =		m_eqr[na] * CNAPL * m_vic;	// mEq	
	m_md[na] =		0.;
	
	m_mpl[k] =		5.5*m_vpl;		// mEq
	m_mis[k] =		(m_mpl[k]/m_vpl)*(m_donan[k]/m_fr)*m_vis;		// mmol
	m_mex[k] =		m_mpl[k]+m_mis[k];		// mmol
	m_mic[k] =		m_eqr[k] * 5.5 * m_vic;		// mEq
	m_md[k] =		0.;

	m_mpl[hco3] =	18.*m_vpl;		// mEq
	m_mis[hco3] =	(m_mpl[hco3]/m_vpl)*(m_donan[hco3]/m_fr)*m_vis;		// mmol
	m_mex[hco3] =	m_mpl[hco3]+m_mis[hco3];		// mmol
	m_mic[hco3] =	m_eqr[hco3] * 18. * m_vic;	// mEq	
	m_md[hco3]  =	0.;

	// ������ ������ (�������� �������ܿ� �Ȱ����� ��)
	m_miceq =	m_cic*m_vic - m_mic[ur]	- m_mic[k] - m_mic[na] - m_mic[cr] - m_mic[hco3] - m_micp; 
	m_mexeq =	(m_cis - (m_mis[ur]+m_mis[k]+m_mis[na]+m_mis[cr]+m_mis[hco3]+m_misp)/m_vis) * (m_vis+m_vpl); 
}

double HD_saveic()
{
	double dummy = 60.047/10.;
	
	if(m_bpf==2){					// inverse algorithm phd
		m_fp[5] = fopen("phd.dat", "wt");
		fprintf(m_fp[5],	"t\t Ce\t Cd\t Me\n");	
	}
	else {
		m_fp[ur] =		fopen("CUr.dat", "wt");
		m_fp[cr] =		fopen("CCr.dat", "wt");
		m_fp[na] =		fopen("CNa.dat", "wt");
		m_fp[k]  =		fopen("CK.dat", "wt");
		m_fp[hco3] =	fopen("CHCO3.dat", "wt");

		m_fp[6] =		fopen("V.dat", "wt");
		m_fp[7] =		fopen("MNa.dat", "wt");
		m_fp[8] =		fopen("MK.dat", "wt");
		m_fp[9] =		fopen("dNadt.dat", "wt");
		m_fp[10] =		fopen("dKdt.dat", "wt");
		m_fp[11] =		fopen("FA.dat", "wt");
		m_fp[12] =		fopen("Osmotic.dat", "wt");
		m_fp[13] =		fopen("dVicdt.dat", "wt");
		m_fp[14] =		fopen("Vratio.dat", "wt");
		m_fp[15] =		fopen("JNa.dat", "wt");		
		
		fprintf(m_fp[6],	"t\t m_vic\t m_vis\t m_vpl\n");
		fprintf(m_fp[ur],	"t\t CicUr\t CexUr\t CisUr\t CplUr\t CdUr\n");
		fprintf(m_fp[cr],	"t\t CicCr\t CexCr\t CdCr\n");
		fprintf(m_fp[na],	"t\t CicNa\t CexNa\t CisNa\t CplNa\t CdNa\n");
		fprintf(m_fp[k],	"t\t CicK\t CexK\t CdK\n");		
		fprintf(m_fp[hco3], "t\t CicHCO3\t CexHCO3\t CdHCO3\n");		
		fprintf(m_fp[7],	"t\t MicNa\t MexNa\n");		
		fprintf(m_fp[8],	"t\t MicK\t MexK\n");		
		fprintf(m_fp[9],	"t\t dNaexdt\n");	
		fprintf(m_fp[10],	"t\t dKexdt\n");	
		fprintf(m_fp[11],	"t\t Fa\t Ra\n");	
		fprintf(m_fp[12],	"t\t Cic\t Cex\n");	
		fprintf(m_fp[13],	"t\t dVicdt\n");	
		fprintf(m_fp[14],	"t\t Vratio\n");	
		fprintf(m_fp[15],	"t\t J(Na)\n");	
/*		fprintf(m_fp[6],	"%f\t%f\t%f\t%f\n ",m_tm, m_vic, m_vis,	m_vpl);
		fprintf(m_fp[ur],	"%f\t%f\t%f\t%f\t%f\t%f\n ",m_tm, m_mic[ur]/m_vic*dummy, m_mex[ur]/(m_vis+m_vpl)*dummy, m_mis[ur]/m_vis*dummy, m_mpl[ur]/m_vpl*dummy, m_cd[ur]*dummy);
		fprintf(m_fp[cr],	"%f\t%f\t%f\t%f\n ",m_tm, m_mic[cr]/m_vic, m_mis[cr]/m_vis, m_cd[cr]);
		fprintf(m_fp[na],	"%f\t%f\t%f\t%f\t%f\t%f\n ",m_tm, m_mic[na]/m_vic, m_mex[na]/(m_vis+m_vpl), m_mis[na]/m_vis, m_mpl[na]/m_vpl, m_cd[na]);
		fprintf(m_fp[k],	"%f\t%f\t%f\t%f\n ",m_tm, m_mic[k]/m_vic,	m_mis[k]/m_vis, m_cd[k]);
		fprintf(m_fp[hco3], "%f\t%f\t%f\t%f\n ",m_tm, m_mic[hco3]/m_vic,	m_mis[hco3]/m_vis, m_cd[hco3]);
		fprintf(m_fp[7],	"%f\t%f\t%f\t%f\n ",m_tm, m_mic[na], m_mis[na]);
		fprintf(m_fp[8],	"%f\t%f\t%f\t%f\n ",m_tm, m_mic[k], m_mis[k]);
		fprintf(m_fp[12],	"%f\t%f\t%f\n",		m_tm, m_cic, m_cis);
		fprintf(m_fp[14],	"%f\t%f\n",			m_tm, (m_vis+m_vpl)/m_vic);
		*/
	}
	return 1.;
}

void HD_euler()
{
	// Euler Method
	double vicnew	=	m_vic		+ HD_dvicdt()		* m_dt;
	double visnew	=	m_vis		+ HD_dvisdt()		* m_dt;
	double vplnew	=	m_vpl		+ HD_dvpldt()		* m_dt;
	double vdnew	=	m_vd;		// ������ ���� ���� : ������ ����� (10L)
	
	double micurnew =	m_mic[ur]	+ HD_dmicdt(ur)		* m_dt;
	double miccrnew =	m_mic[cr]	+ HD_dmicdt(cr)		* m_dt;
	double micnanew =	m_mic[na]	+ HD_dmicdt(na)		* m_dt;
	double micknew	=	m_mic[k]	+ HD_dmicdt(k)		* m_dt;
	double michco3new = m_mic[hco3]	+ HD_dmicdt(hco3)	* m_dt;
	
	double mexurnew =	m_mex[ur]	+ HD_dmexdt(ur)		* m_dt;
	double mexcrnew =	m_mex[cr]	+ HD_dmexdt(cr)		* m_dt;
	double mexnanew =	m_mex[na]	+ HD_dmexdt(na)		* m_dt;
	double mexknew	=	m_mex[k]	+ HD_dmexdt(k)		* m_dt;
	double mexhco3new=	m_mex[hco3]	+ HD_dmexdt(hco3)	* m_dt;
	
	// ������ ���ۿ����� ���� ���� - ������ ���
	double mdurnew =	m_md[ur]	+ HD_dmddt(ur)		* m_dt;
	double mdcrnew =	m_md[cr]	+ HD_dmddt(cr)		* m_dt;
	double mdnanew =	m_md[na]	+ HD_dmddt(na)		* m_dt;
	double mdknew	=	m_md[k]		+ HD_dmddt(k)		* m_dt;
	double mdhco3new=	m_md[hco3]	+ HD_dmddt(hco3)	* m_dt;
	m_cd[ur] = mdurnew/m_vd;

	// Backup
	m_vic	=	vicnew;	
	m_vis	=	visnew;
	m_vpl	=	vplnew;	
	m_vd	=	vdnew;	// ������ ����
	m_mic[ur] =	micurnew;	
	m_mic[cr] =	miccrnew;	
	m_mic[na] =	micnanew;	
	m_mic[k] =	micknew;	
	m_mic[hco3]=michco3new;	
	m_mex[ur] =	mexurnew;	
	m_mex[cr] =	mexcrnew;	
	m_mex[na] =	mexnanew;	
	m_mex[k] =	mexknew;	
	m_mex[hco3]=mexhco3new;	
	// ������ ���ۿ����� ���� ���� - ������ ���
	m_md[ur] =	mdurnew;
	m_md[cr] =	mdcrnew;
	m_md[na] =	mdnanew;
	m_md[k] =	mdknew;
	m_md[hco3] =mdhco3new;

	for(int i=0; i<5; i++){
		m_mpl[i] = (m_mex[i]*m_fr*m_vpl/m_vis/m_donan[i])/(1.+ m_fr*m_vpl/m_donan[i]/m_vis);
		m_mis[i] = m_mex[i]-m_mpl[i];
	}
}

int HD_filewrite()
{
	double dummy = 60.047/10.;
	fprintf(m_fp[6],	"%f\t%f\t%f\t%f\n ",	m_tm, m_vic, m_vis, m_vpl);
	fprintf(m_fp[ur],	"%f\t%f\t%f\t%f\t%f\t%f\n ",m_tm, m_mic[ur]/m_vic*dummy, m_mex[ur]/(m_vis+m_vpl)*dummy, m_mis[ur]/m_vis*dummy, m_mpl[ur]/m_vpl*dummy, m_cd[ur]*dummy);
	fprintf(m_fp[cr],	"%f\t%f\t%f\t%f\n",	m_tm, m_mic[cr]/m_vic, m_mex[cr]/(m_vis+m_vpl), m_cd[cr]);
 	fprintf(m_fp[na],	"%f\t%f\t%f\t%f\t%f\t%f\n ",m_tm+60., m_mic[na]/m_vic, m_mex[na]/(m_vis+m_vpl), m_mis[na]/m_vis, m_mpl[na]/m_vpl, m_cd[na]);
	fprintf(m_fp[k],	"%f\t%f\t%f\t%f\n",	m_tm, m_mic[k]/m_vic,	m_mex[k]/(m_vis+m_vpl), m_cd[k]);
	fprintf(m_fp[hco3], "%f\t%f\t%f\t%f\n",	m_tm, m_mic[hco3]/m_vic, m_mex[hco3]/(m_vis+m_vpl), m_cd[hco3]);
	//fprintf(m_fp[7],	"%f\t%f\t%f\t%f\n",	m_tm, m_mic[na], m_mex[na]);
	//fprintf(m_fp[8],	"%f\t%f\t%f\t%f\n",	m_tm, m_mic[k], m_mex[k]);
	//fprintf(m_fp[9],	"%f\t%f\n",	m_tm, HD_dmexdt(na));
	//fprintf(m_fp[10],	"%f\t%f\n",	m_tm, HD_dmexdt(k));
	fprintf(m_fp[11],	"%f\t%f\t%f\n",	m_tm, m_fa, m_rv);
	//fprintf(m_fp[12],	"%f\t%f\t%f\n",	m_tm, m_cic, m_cis);
	fprintf(m_fp[14],	"%f\t%f\n",	m_tm, (m_vis+m_vpl)/m_vic);
	return 1;
}

int HD_fileclose()
{
	printf("HD fileclose func");
	if(m_bpf==2) {
		fprintf(m_fp[5], "eof");		fclose(m_fp[5]);
	}
	else {
		fprintf(m_fp[ur], "eof");		fclose(m_fp[ur]);
		fprintf(m_fp[cr], "eof");		fclose(m_fp[cr]);
		fprintf(m_fp[na], "eof");		fclose(m_fp[na]);
		fprintf(m_fp[k], "eof");		fclose(m_fp[k]);
		fprintf(m_fp[hco3], "eof");		fclose(m_fp[hco3]);
		fprintf(m_fp[6], "eof");		fclose(m_fp[6]);
		fprintf(m_fp[7], "eof");		fclose(m_fp[7]);
		fprintf(m_fp[8], "eof");		fclose(m_fp[8]);
		fprintf(m_fp[9], "eof");		fclose(m_fp[9]);
		fprintf(m_fp[10], "eof");		fclose(m_fp[10]);
		fprintf(m_fp[11], "eof");		fclose(m_fp[11]);
		fprintf(m_fp[12], "eof");		fclose(m_fp[12]);
		fprintf(m_fp[13], "eof");		fclose(m_fp[13]);
		fprintf(m_fp[14], "eof");		fclose(m_fp[14]);
	}
	return 1;
}

double HD_dvicdt()
{
	double dvdt = m_kf*(HD_cic() - HD_cis());			// m_Kf : �������� �� ������
	return dvdt;
}

double HD_dvisdt()
{
	double dvdt = -m_kf*(HD_cic() - HD_cis())	+ HD_fa() -HD_rv();  // Fa : ���� ������, Rv : ���� ������
	return 	dvdt;
}

double HD_dvpldt()
{
	double dvdt = -HD_fa() + HD_rv() - HD_qf();	// Qf : �ʿ�����
	return dvdt;
}

double HD_dmicdt(SOLUTES s)
{
	double dmdt = -m_ks[s] * (m_mic[s]/m_vic - m_eqr[s] * m_mis[s]/m_vis);	// Diffusion
	return dmdt;
}

double HD_dmexdt(SOLUTES s)
{
	double dmdt = m_ks[s] *(m_mic[s]/m_vic - m_eqr[s] *m_mis[s]/m_vis) - HD_js(s);	// mmol/min
	return dmdt;
}

double HD_dmddt(enum SOLUTES s)
{
	static double t = 0.;
	if(m_bdregen==TRUE)	// ������ ��� ��ư�� ������������.
	{
		// ------------������ �����Ƹ� �����ϴµ� 30�� �������� �� �������� ���Ƴ�����----
		if(s==ur) {	
			t += m_dt;
			if(t>30)	t = 0;
			double B5	=	5.*pow(10., -9);
			double B4	=	-1.*pow(10., -6);
			double B3	=	8.*pow(10., -5);
			double B2	=	-0.0025;
			double B1	=	0.0085;
			double A	=	0.9959;
			m_crr = A + B1*t + B2*pow(t,2) + B3*pow(t,3) + B4*pow(t,4) + B5*pow(t,5);
			m_crr = 1. -  m_crr;
			// y = 5E-09x5 - 1E-06x4 + 8E-05x3 - 0.0025x2 + 0.0085x + 0.9956

			//----------������ UREA ������ ------------------------
			m_outflow = m_qd*m_md[ur]/m_vd;
			m_inflow = (m_outflow + HD_js(s)) * m_crr;
			double dmdt = m_inflow - m_outflow;			//������ - ������ 
			return dmdt;
		}
		return 0;
	}
	else								// ������ ������ ���
		return 0;
}

double HD_cic()				// ������ ������ ���
{
	m_cic = (m_mic[cr] +m_mic[hco3] +m_mic[k] +m_mic[na] +m_mic[ur] +m_micp +m_miceq)/m_vic;
	return m_osmosis*m_cic;
}

double HD_cis()
{
	m_cis = (m_mis[cr]+m_mis[hco3]+m_mis[k] + m_mis[na] + m_mis[ur] + m_misp)/m_vis + m_mexeq/(m_vpl+m_vis);
	return m_osmosis*m_cis;
}

double HD_fa()
{
	m_fa = m_la*(m_pac - HD_pis() - HD_oncpl() + HD_oncis());
	return m_fa;
}

double HD_rv()
{
	m_rv = m_lv*(HD_pis() - m_pvc + HD_oncpl() - HD_oncis());
	return m_rv;
}

double HD_oncis()
{
	return 2.8*m_misp/m_vis + 0.18*pow(m_misp/m_vis,2) + 0.012*pow(m_misp/m_vis,3);
}

double HD_oncpl()
{
	return 2.1*m_mplp/m_vpl + 0.16*pow(m_mplp/m_vpl,2) + 0.009*pow(m_mplp/m_vpl,3);	
}

double HD_pis()
{
	double c = m_eis * (m_vis - m_vis) + m_pisn;
	return c;
}

double HD_js(SOLUTES s)
{
	if(m_harmonic){
		m_qb = 300. + m_a*sin(m_w*m_tm);
		m_qd = 500. + m_a*sin(m_w*m_tm+PI/2.);
	}

 	if(m_tm>m_optm)	return 0.;
	if(s==na && m_bpf==1)	// profiled hemodialysis �϶�
	{
		if(m_pft<3)
			m_cd[s] = m_pcdna[m_i];
		else if(m_pft==3)						// ����
			m_cd[s] = (CNAPL + 40.) - m_tm/3.;
		else if(m_pft==4){						// �������� 
			m_cd[s] = (CNAPL + 7.) - 12./m_optm * m_tm;
		}
		else if(m_pft==5){						// ���
			if(m_tm<m_optm/6.)			m_cd[s] = CNAPL + 7.;
			else if(m_tm<m_optm*2./6.)	m_cd[s] = CNAPL - 5.;
			else if(m_tm<m_optm*3./6.)	m_cd[s] = CNAPL + 7.;
			else if(m_tm<m_optm*4./6.)	m_cd[s] = CNAPL - 5.;
			else if(m_tm<m_optm*5./6.)	m_cd[s] = CNAPL + 7.;
			else if(m_tm<m_optm)		m_cd[s] = CNAPL - 5.;
		}
	}
	//m_d[s] = HD_cald(s, m_qb, m_qd, m_koa[s]);			// û���� ���
	m_d[s] = 0.0562;
	double c1 = HD_qf() * m_mpl[s]/m_vpl/m_fr 
		+ m_d[s] * (1.-HD_qf()/m_qb) * (m_donan[s]*m_mpl[s]/m_vpl/m_fr - m_cd[s]);
	return c1;
}

void HD_inversealgorithm(double* pme, double* pcd)
{
	double tend = m_optm;	// min
	double a2, a1, a0;
	//me0 = CNAPL*m_vpl + (m_mpl[na]/m_vpl)*(m_donan[na]/m_fr)*m_vis;		// �ʱ� ������ Na ����

	if(m_pft==dnin){
		a2 = 0.00013888889;		// �Ʒ�����
		a1 = -0.05;
		a0 = 146.;
	}
	else if(m_pft==linin){
		a2		= 0.;													// ����
		a1		= -(CNAPL - CNAD)/m_optm;	
		a0		= 146;
	}
	else if(m_pft==upin){

		a2 = -0.00013888889;	// ���κ���
		a1 = 0.016666667;	
		a0 = 146;
	}
	else{
		printf("Na+ Profile check error\n");
		return;
	}
	a2	*= (m_vis+m_vpl);	// ����
	a1	*= (m_vis+m_vpl);	// ����
	a0	*= (m_vis+m_vpl);	// ����

	m_d[na] = HD_cald(na, m_qb, m_qd, m_koa[na]);			// û���� ���
	
	*pme			= a0 + a1*m_tm + a2*pow(m_tm, 2); // exNa�� ����
	double j		= -(a1 + 2.*a2*m_tm);	// ������ �̺�; exNa�� ������ȭ��; �����̵���			

	if(m_harmonic){		// ���װ� �������� �ڵ���
		m_qb = 300 + m_a*sin(m_w*m_tm);
		m_qd = 500 + m_a*sin(m_w*m_tm+PI/2.);
	}
	*pcd = (j - HD_qf()*(*pme)/(m_vis+m_vpl)) / m_d[na]/(1. - HD_qf()/m_qb) + (*pme)/(m_vis+m_vpl);
	//*pcd = (HD_qf()*(*pme)/(m_vis+m_vpl) - j) / m_d[na]/(1. - HD_qf()/m_qb) + (*pme)/(m_vis + m_vpl);
}

double HD_qf()
{
	//if(m_tm<m_optm)	return 0.;				// No UF
	if(m_tm<m_optm)	return 1./60.;		// 1L/hr
	//if(m_tm<m_optm)	return 1./60.;		// 1L/hr
	else					return 0.;
}

double HD_cald(enum SOLUTES s, double qb, double qd, double koa)
{
	double e1 = koa*(1.-qb/(double)qd)/qb;
	double e11 = (double) exp(e1);
	double dialysance = (e11-1.)/(e11/qb - 1./(double)qd);
	return dialysance;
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
/* Convolution part to calculate Impulse Response Function*/
// static double sumResponse(double coeffs[], int start, int end)
double sumResponse(double coeffs[], int start, int end)
{
  double sum = 0.0;  int i;
  for (i = start; i < end; i++)
    sum += coeffs[i] * Shist[(top + i) % Slength]; /* more modulus math */
  return sum;
}

/* Prepare a list of coeffs to match given triangle ramp parameters. */
// static void mkRamp(double* coeffs, double start, double peak, double end, double area)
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

// static double sumResponse2(double coeffs[], int start, int end) 
double sumResponse2(double coeffs[], int start, int end) 
{
  double sum = 0.0;  int i;
  for (i = start; i < end; i++) 
    sum += coeffs[i] * Shist2[(top2 + i) % Slength]; /* more modulus math */
  return sum;
}

/* Prepare a list of coeffs to match given triangle ramp parameters. */
// static void mkRamp2(double* coeffs, double start, double peak, double end, double area)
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

static double aCoeff[Slength], bCoeff[Slength], pCoeff[Slength],aVCoeff[Slength];
static int aStart, aEnd, bStart, bEnd, pStart, pEnd, aVStart, aVEnd;

void setupCoeffs() /* Here we define the shapes of coefficient arrays */
{

	scaleSignal(0.0); /*zero out everything*/
	// coeffs[], start, peak, end, area
	// alpha sympathetic IRF to R
	mkRamp(aCoeff, 2.5, 4.5, 30.0, 1.0);	// aCoeff[]�� �����Ű� ���� ��� ����
	aStart = 2.5 / Sgran; 
	aEnd = 30.0 / Sgran;

	// alpha Sympathetic IRF to V
	mkRamp(aVCoeff, 5.0, 7.0, 40.0, 1.0);
	aVStart = 5.0 / Sgran;
	aVEnd = 40.0 / Sgran;

	// Betha sympathetic IRF
	mkRamp(bCoeff, 2.5, 3.5, 15.0, 1.0);	// bCoeff[]�� �����Ű� ���� ��� ����
	bStart = 2.5 / Sgran; 
	bEnd = 15.0 / Sgran;

	// Parasympathetic IRF
	mkRamp(pCoeff, 0.59, 0.70, 1.0, 1.0);	// pCoeff[]�� �����Ű� ���� ��� ����
	pStart = 0.59 / Sgran; 
	pEnd = 1.0 / Sgran;
}

/* Reflex arc replacement when reflexes are off */
// static void NoReflex()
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
// static void Reflexes()
/* Reflexes is refer to Arterial baroreflex */

/* Reflex arc calculations, performed at ~2 times per beat granularity */
/* Arterial Baroreflex part */
void Reflexes()
{
	//double i, r, v, p; /* DeBoer's lower-case deviation variables */
	double r, p, pR ,I, v, i, fac2; /* DeBoer's lower-case deviation variables */
	//double alphaResp, betaResp, paraResp, vResp, I;
	static double rho = 0.2   / 0.5088; /* Max Cl deviation / Max i */
	static double nu  = 750.0 / 0.5088; /* Max V0 deviation / Max i */


	fac2=(23./18.- 5./18.*cvptest/3.2);

	/* Calculate current levels of autonomic reflex activity based on past ABP*/

	/*
	alpharesp 	: R,
	alphaVResp 	: V,
	betaResp 	: HR, 
	paraResp 	: HR, 
	 
	betaLResp 	: Clsys, 
	betaRResp 	: Crsys */
	
	/*
	aCoeff 	: R
	aVCoeff : V
	bCoeff	: beta
	pCoeff	: para
	*/

	// alphaResp = alphaGain * sumResponse(aCoeff, aStart, aEnd) * 0.001; 
	// betaResp  = betaGain  * sumResponse(bCoeff, bStart, bEnd) * 0.001;
	// paraResp  = paraGain  * sumResponse(pCoeff, pStart, pEnd) * 0.001;
	
	alphaResp = G_ALPHA_R  * sumResponse(aCoeff,  aStart, aEnd)  * 0.001;
	alphaVResp= G_ALPHA_V  * sumResponse(aVCoeff, aVStart, aVEnd)* 0.001;

	betaResp  = G_BETA_HR  * sumResponse(bCoeff,  bStart, bEnd)  * 0.001;
	betaLResp = G_BETA_L   * sumResponse(bCoeff,  bStart, bEnd)  * 0.001;
	betaRResp = G_BETA_R   * sumResponse(bCoeff,  bStart, bEnd)  * 0.001;

	paraResp  = G_PARA_HR  * sumResponse(pCoeff,  pStart, pEnd)  * 0.001;

	/* Interbeat interval (small-signal model) from DeBoer */

	i = fac2 * ((hrActive ? betaResp + paraResp : 0.0) - betaTone + paraTone);

	/* HR determined by both symp. and parasymp. responses */


	/* Systolic capacitance linear feedback, scaled to change Clsys and Crsys/3
	* by a maximum of 0.2 mmHg/ml.  This conforms to Guyton's assertion that
	* contractility can double with exercise, and stays anove simulation bound
	* of 0.2 for Clsys.
	*/

	// p = rho * ((cActive ? betaResp : 0.0) - betaTone)*2; 
	p = ((cActive ? betaLResp : 0.0) - betaTone);
	pR = ((cActive ? betaRResp : 0.0) - betaTone);
	 
	/* Clsys and Crsys/3 deviations */

	/* Peripheral resistance (small-signal model) from DeBoer */
	// r = -1.25*((rActive ? alphaResp : 0.0) - alphaTone)*5.;

	r = ((rActive ? alphaResp : 0.0) - alphaTone);

	/* Venous zero-pressure volume (reflecting venous tone) feedback scaled for
	* a maximum of 500cc deviation from reference.  This comes from Guyton,
	* who says venous pooling can vary between 600cc and 2600cc from tonus.
	*/
	// v =   * ((vActive ? alphaResp : 0.0) - alphaTone);

	v = ((vActive ? alphaVResp : 0.0) - alphaTone);

	/* Add either feedback signal deviation or pure tonus data 
	* to controlled variables.
	*/

	// Heart rate
	I = 60./hr +  i;

	sigHR = (I<0.25) ? 60/0.25 : 60./I;   /* max HR signal of 240 */
	if(sigHR>250)	sigHR = 250.0;	// �ɹڵ���1
	if(sigHR<0)		sigHR=0.0;		// �ɹڵ���2
	
	// Cardiac Contractility
	sigCl = Clsys+p;				// ��������1
	if (sigCl<0.2) sigCl = 0.2;		
	
	// sigCr = Crsys + 3*p; 			// ��������2
	sigCr = Crsys + pR; 			
	if (sigCr<0.6) sigCr = 0.2;	

	// Arterial peripheral resistance
	sigRup  = Rup + r;				// ��������1
	if (sigRup<0.1) sigRup = 0.1;
	
	sigRsp  = Rsp + r;				// ��������2
	if (sigRsp<0.1) sigRsp = 0.1;
	
	sigRll1 = Rll1+ r;				// ��������3
	if (sigRll1<0.1) sigRll1 = 0.1;
	
	sigRll2 = Rll2;					// ��������4
	
	sigRk   = Rk  + r;				// ��������5
	if (sigRk<0.1) sigRk = 0.1;

	// Unstressed Volume
	sigVll1 = Vll01 + v*0.15;		// ���ʺ���1
	if (sigVll1<0.0) sigVll1  = 0.0;
	
	sigVsp  = Vsp0 + v*0.60;		// ���ʺ���3
	if (sigVsp<0.0) sigVsp  = 0.0;
	
	sigVup  = Vup0 + v*0.20;		// ���ʺ��� 4
	if (sigVup<0.0) sigVup  = 0.0;
	
	sigVk   = Vk0  + v*0.05;		// ���ʺ��� 5
	if (sigVk<0.0) sigVk   = 0.0;

	// sigVll1 = Vll01 + v;		// ���ʺ���1
	// if (sigVll1<0.0) sigVll1  = 0.0;
	
	// sigVsp  = Vsp0 + v;		// ���ʺ���3
	// if (sigVsp<0.0) sigVsp  = 0.0;
	
	// sigVup  = Vup0 + v;		// ���ʺ��� 4
	// if (sigVup<0.0) sigVup  = 0.0;
	
	// sigVk   = Vk0  + v;		// ���ʺ��� 5
	// if (sigVk<0.0) sigVk   = 0.0;
}


/* Reflex arc calculations, performed at ~2 times per beat granularity */
/* Cardiopulmonary Reflexes */
void VReflexes()
{
  double alphaResp2, alphaVResp2;
  static double nu2  = 2756.*4.; /* Max V0 deviation / Max i */


  /* Calculate current levels of autonomic reflex activity based on past ABP*/
//   alphaResp2 = alphaGain2 * sumResponse2(aCoeff, aStart, aEnd) * 0.001;

	alphaResp2  = G2_ALPHA_R * sumResponse2(aCoeff,  aStart, aEnd)  * 0.001;
	alphaVResp2 = G2_ALPHA_V * sumResponse2(aVCoeff, aVStart, aVEnd)* 0.001;


  /* Peripheral resistance (small-signal model) from DeBoer */

//   r2 = -1.0*6.5*((rActive2 ? alphaResp2 : 0.0) - alphaTone2)*8.;

  r2 = ((rActive2 ? alphaResp2 : 0.0) - alphaTone2);
  /* Venous zero-pressure volume (reflecting venous tone) feedback scaled for
   * a maximum of 500cc deviation from reference.  This comes from Guyton,
   * who says venous pooling can vary between 600cc and 2600cc from tonus.
   */

//   v2 = nu2*((vActive2 ? alphaResp2 : 0.0) - alphaTone2); 
  
  v2 = ((vActive2 ? alphaVResp2 : 0.0) - alphaTone2); 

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

    // sigVll1  = sigVll1 + v2; 
    // sigVsp  = sigVsp + v2; 
    // sigVup  = sigVup + v2; 
    // sigVk   = sigVk  + v2; 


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


    // sigVll1  = Vll01 + v2; 
    // sigVsp  = Vsp0 + v2; 
    // sigVup  = Vup0 + v2; 
    // sigVk   = Vk0  + v2;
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
  	double T = 60./hr;	// �ɹڵ� �ֱ� // BCL in second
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
	
	// printf("Rup \t= %f,\nRk \t= %f,\nRsp \t= %f,\nRll1 \t= %f,\nRsup \t= %f\n",Rup,Rk,Rsp,Rll1,Rsup);
	// printf("Rll2 \t= %f,\nRk2 \t= %f,\nRsp2 \t= %f,\nRab \t= %f,\nRinf \t= %f\n",Rll2,Rk2,Rsp2,Rab,Rinf);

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
		// printf("thorax volume b[%d] = %lf\n", i, b[i]);

    // printf("====== Initial Parameter =================================\n");
    // printf("bv\t= %f,\nVup0\t= %f,\nVsp0\t= %f,\nVk0\t= %f,\nVll01\t= %f\n",bv,Vup0,Vsp0,Vk0,Vll01);
    // printf("Rsp2\t= %f,\nCsp\t= %f,\nCk\t= %f,\nCll\t= %f,\nCab\t= %f\n",Rsp2,Csp,Ck,Cll1,Cab);
    // printf("Cldias\t= %f,\nCrdias\t= %f,\nCPa\t= %f,\nCa\t= %f\n",Cldias,Crdias,CPa,Ca);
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

	// kimoo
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

	cum_t2 += dt;
	cum_tt += dt;
	abp_n++;
	sum_n++;
	cum_abp += x[1]*dt; // Integral of ABP
	cum_abp2+= x[9]*dt;
	sum_cvp+= x[9]*dt;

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
			senabp = cum_abp/abp_n; // Average
			sencvp = cum_abp2/abp_n;
			iiii = 1;
		}   
		/* save signal for the last 40 (sgran) milliseconds */
		newabp = senabp;
		static const double H_CAROTID = -0.30; // di atas jantung
		double pbias_car = hydrostatic_bias(H_CAROTID, tilt_angle(x[13]));
		double P_aff = senabp + pbias_car; // lebih rendah saat head-up

		s = 18.0 * atan((P_aff - aSetpoint)/18.0);

		// s = 18.0*atan((senabp - aSetpoint)/18.0);  /* from DeBoer */
		s2 = 10.0*atan((sencvp - aSetpoint2)/10.0);  
		cvptest = sencvp;
		sum_n = 0.0;
		saveS(s); /* enqueue this average pressure */
		saveS2(s2); /* enqueue this average pressure */
		cum_t2 -= Sgran; 
		//    abp_n = 0; cum_abp = 0; cum_abp2 = 0; cum_tt=0.0; 

		// if(reflexesOn)  
		// 	Reflexes(); 
		// else            
		// 	NoReflex();
		// if(vreflexesOn)  
		// 	VReflexes(); 
		// else             
		// 	NoVReflex();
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
		bpmax=-1.e10;bpmin=1.e10;cvpmin=1.e10;cvpmax=-1.e10;hrmax=-1.e10;hrmin=1.e10;
		x[16] = 0.0; /* reset tblc index, which starts a beat. */
		cum_hr = 0.0; cum_t = 0.0; n = 0; /* reset summation "IPFM" integral */
		senabp=cum_abp/cum_tt;
		sencvp=cum_abp2/cum_tt;

		cvp=cum_abp2/cum_tt;
		abp_n = 0; cum_abp = 0; cum_abp2 = 0, cum_tt=0.0; 
		btconst(); /* reset simulation constants for next beat */

		StrokeVolume = LVVMax-LVVMin;
		LVVMax=-1000.0; LVVMin=1000.0;

		// ====== Tambahan: kumpulkan output per-beat ======
		double t_beat = x[13];               // waktu beat (s)
		// cycle-averaged ABP/CVP dari integrasi beat terakhir
		// senabp/sencvp sudah dihitung tepat sebelum reset cum_abp/cum_abp2/cum_tt
		double abp_avg = senabp;
		double cvp_avg = sencvp;

		// HR per beat dari RR interval
		double hr_beat = NAN;
		if (!std::isnan(g_last_beat_time)) {
			double rr = t_beat - g_last_beat_time; // detik
			if (rr > 1e-6) hr_beat = 60.0 / rr;
		}
		g_last_beat_time = t_beat;

		g_bt_t.push_back(t_beat);
		g_bt_abp.push_back(abp_avg);
		g_bt_cvp.push_back(cvp_avg);
		g_bt_sv.push_back(StrokeVolume);
		g_bt_hr.push_back(hr_beat);


		fprintf(fp_sv, "%lf,%lf\n", x[13], StrokeVolume);
	}
}


// void eqns(double dxdt[], int i, double x[]) 
// {
// 	double pai=3.141592;

// 	double Cll01 = NCLL1;
// 	double Csp0 = NCSP;
// 	double Cab0 = NCAB;

// 	// ��ü �����з�
// 	double pbias1 = 0.0, pbias3 = 0.0, pbias4 = 0.0;
// 	if (TILT_ENABLED && x[13] >= TILT_START && x[13] < TILT_END) {
// 		double a = tilt_angle(x[13]);
// 		pbias1 = hydrostatic_bias(H_LEG,   a);
// 		pbias3 = hydrostatic_bias(H_SPLAN, a);
// 		pbias4 = hydrostatic_bias(H_ABD,   a);
// 	}

// 	double pb_leg=0., pb_sp=0., pb_ab=0., pb_ivc=0., pb_svc=0., pb_upv=0.;
//     if (TILT_ENABLED && x[13] >= TILT_START && x[13] < TILT_END) {
//         double a = tilt_angle(x[13]);
//         pb_leg = hydrostatic_bias(H_LEG,   a);
//         pb_sp  = hydrostatic_bias(H_SPLAN, a);
//         pb_ab  = hydrostatic_bias(H_ABD,   a);
//         pb_ivc = hydrostatic_bias(H_IVC,   a);
//         pb_svc = hydrostatic_bias(H_SVC,   a);
//         pb_upv = hydrostatic_bias(H_UP_V,  a); // kalau mau dipakai untuk xpup/xpsup
//     }

// 	double dpbiasdt1=0.0;
// 	double dpbiasdt3=0.0;
// 	double dpbiasdt4=0.0;

// 	double dPtran1 = x[4] + pbias1;	// legs tmp
// 	double dPtran3 = x[3] + pbias3;	// Splach tmp
// 	double dPtran4 = x[7] + pbias4;	// AVC tmp

// 	double dvll1max = 1000.0;
// 	double dvspmax = 1500.0;
// 	double dvabmax = 650.0;
	
// 	if(dPtran1>0.0) {	// legs tmp
// 		double temm = pai*Cll01/2.0/dvll1max;
// 		Cll1 = Cll01/(1.0+temm*temm*dPtran1*dPtran1);
// 		Vll1 = 2.0*dvll1max/pai*atan(temm*dPtran1);
// 	} else {
// 		Cll1 = Cll01*exp(dPtran1*Cll01/Vll01);
// 		Vll1 = Vll01*(exp(dPtran1*Cll01/Vll01) - 1.0);
// 	}

// 	if(dPtran3 > 0.0) {	// Splach tmp
// 		double temm = pai*Csp0/2.0/dvspmax;
// 		Csp = Csp0/(1.0+temm*temm*dPtran3*dPtran3);
// 		Vsp = 2.0*dvspmax/pai*atan(temm*dPtran3);
// 	} else {
// 		Csp = Csp0*exp(dPtran3*Csp0/Vsp0);
// 		Vsp = Vsp0*(exp(dPtran3*Csp0/Vsp0) - 1.0);
// 	}

// 	if(dPtran4 > 0.0) {	// AVC tmp
// 		double temm = pai*Cab0/2.0/dvabmax;
// 		Cab = Cab0/(1.0+temm*temm*dPtran4*dPtran4);
// 		Vab = 2.0*dvabmax/pai*atan(temm*dPtran4);
// 	} else {
// 		Cab = Cab0*exp(dPtran4*Cab0/Vab0);
// 		Vab = Vab0*(exp(dPtran4*Cab0/Vab0) - 1.0);
// 	}
// 	/* ============================================================== */


// 	// Tekanan luminal efektif (punya kolom hidrostatik)
// 	double xpll1_eff = xpll1 + pb_leg;
// 	double xpsp_eff  = xpsp  + pb_sp;
// 	double xpab_eff  = xpab  + pb_ab;
// 	double xpsup_eff = xpsup + pb_svc;   // SVC (di atas jantung, pb_svc negatif saat HUT)
// 	double xpinf_eff = xpinf + pb_ivc;   // IVC (di bawah jantung, pb_ivc positif saat HUT)
// 	// (opsional) upper bed node:
// 	double xpup_eff  = xpup  + pb_upv;


// 	// ����
// 	// qli =	DLI ? (xpPv - xpl)/Rli  : 0.;
// 	// qlo =	DLO ? (xpl - xpa)/Rlo  : 0.;

// 	// qup1 =	(xpa - xpup)/sigRup;
// 	// qup2 =	DRI1 ? (xpup - xpsup)/Rup2 : 0.;

// 	// qk1  =  (xpa - xpk )/sigRk;
// 	// qk2  =  (xpk - xpab )/Rk2;

// 	// qsp1 =  (xpa - xpsp)/sigRsp;
// 	// qsp2 =  (xpsp - xpab)/Rsp2;

	
// 	// qll1 =  (xpa - xpll1)/sigRll1;
// 	// qll2 =	DLLI ? (xpll1 -xpab)/sigRll2 : 0.0;

// 	// qab =	(xpab -xpinf)/Rab;

// 	// qsup =	DRISUP  ? (xpsup - xpr)/Rsup   : 0.0;
// 	// qinf =	DRIINF  ? (xpinf - xpr)/Rinf   : 0.0;
// 	// qri =	qsup+qinf;
// 	// qro =	DRO ? (xpr - xpPa)/Rro  : 0.;
// 	// qpv =   (xpPa - xpPv)/RPv;

// 	qli = DLI ? (xpPv - xpl)/Rli  : 0.;
// 	qlo = DLO ? (xpl  - xpa)/Rlo  : 0.;

// 	qup1 = (xpa - xpup_eff)/sigRup;
// 	qup2 = DRI1 ? (xpup_eff - xpsup_eff)/Rup2 : 0.;

// 	qk1  = (xpa - xpk )/sigRk;
// 	qk2  = (xpk - xpab_eff)/Rk2;


// 	qsp1 =  (xpa - xpsp_eff)/sigRsp;
// 	qsp2 =  (xpsp_eff - xpab_eff)/Rsp2;

// 	qll1 =  (xpa - xpll1_eff)/sigRll1;
// 	qll2 =  DLLI ? (xpll1_eff - xpab_eff)/sigRll2 : 0.0;
	
// 	qab  =  (xpab_eff - xpinf)/Rab;
// 	// Vena ke RA:
// 	qsup = DRISUP ? (xpsup_eff - xpr)/Rsup : 0.0;  // SVC → RA (RA intratorakal)
// 	qinf = DRIINF ? (xpinf_eff - xpr)/Rinf : 0.0;  // IVC → RA
// 	qri  = qsup + qinf;

// 	qro = DRO ? (xpr - xpPa)/Rro  : 0.;
// 	qpv = (xpPa - xpPv)/RPv;

// 	// �зº�ȭ��
// 	dpldt 	= ((ptht-xpl)*dCldt(i)+qli-qlo)/Cl(i) + dpthdt;

// 	dpadt 	= (qlo-(qup1+qsp1+qll1+qk1))/Ca + A_TH_FRAC*dpthdt;
	
// 	dpupdt 	= (qup1-qup2)/Cup;
// 	dpkdt 	= (qk1-qk2)/Ck;
// 	dpspdt 	= (qsp1-qsp2)/Csp;
// 	dpll1dt = (qll1-qll2)/Cll1;
// 	dpll2dt = 1.0;
// 	dpabdt 	= (qk2+qsp2+qll2-qab)/Cab;
// 	dpsupdt = (qup2-qsup)/Csup + dpthdt;
// 	// dpinfdt = (qab-qinf)/Cinf + dpthdt;
// 	dpinfdt = (qab-qinf)/Cinf;
// 	dprdt 	= ((ptht-xpr)*dCrdt(i)+qri-qro)/Cr(i) + dpthdt;
// 	dpPadt 	= (qro-qpv)/CPa + dpthdt;
// 	dpPvdt 	= (qpv-qli)/CPv + dpthdt;

// 	/* ============================================================== */

// 	double volll1 = Cll1*xpll1+Vll01;

// 	static int numchk=0;
//     if(isave)
// 		numchk++;
//     //if(numchk % 20 == 1)
// 	if(numchk % (4*8) == 1)
//     {
//         /*fprintf(fp_pressure,"%f\t %f\t %f\t %f\t %f\t %f\t %f\t %f\t %f\t %f\t %f\n",
// 			x[13]/60., xpa, xpl, xpr, xpPa, xpll1, xpsp, xpup, xpk, xpab, xpsup);
// 		fprintf(fp_compliance,"%f\t %f\t %f\n",
// 			x[13]/60.,sigCl, sigCr);
// 		fprintf(fp_Q,"%f\t %f\t %f\t %f\t %f\t %f\t %f\n",
// 			x[13] /60., qli,qlo, qll1, qsp1, qk1, qup1);
// 		fprintf(fp_resistance,"%f\t %f\t %f\t %f\t %f\n", 
// 			x[13]/60., sigRll1, sigRsp, sigRk, sigRup);
// 		fprintf(fp_volume,"%f\t %f\t %f\t %f\t %f\t %f\t %f\t %f\n",
// 			x[13]/60., sigVll1, sigVsp, sigVk, sigVup, LVV, bv);
// 		fprintf(fp_hr,"%f\t %f\n", x[13]/60. , sigHR);
// 		fprintf(fp_pv, "%f\t %f\n", LVV, xpl);
// 		//fprintf(fp000,"%f %f %f %f %f %f\n",x[13]/60.+60.,xpl,xpa,xpll1,volll1,sigHR);
// */
// 		// fprintf(fp_pressure,"%f,%f\n", x[13], xpa);
// 		// fprintf(fp_hr,"%f\t %f\t \n", x[13], sigHR);
// 		// fprintf(fp_compliance,"%f\t %f\n", x[13], qlo);
// 		// fprintf(fp_volume,"%f\t %f\n", x[13], qup2+qk2+qsp2+qll2);
// 		// //fprintf(fp_pressure,"%f\t %f\t %f\n", x[13]/60./60., xpa, sigHR, qlo);
// 		// fprintf(fp_resistance,"%f\t %f\t %f\t %f\t %f\t %f\n", 
// 		// 	x[13], sigRup, sigRsp, sigRk, sigRll1, sigRll2);
// 		// fprintf(fp_pv,"%f\t %f\t %f\t %f\t %f\t %f\t %f\n", 
// 		// 	x[13], Rup2, Rsp2, Rk2, Rsup, Rinf, Rab);

// 	}

// 	// static double next_write = 0.0;
// 	if (x[13] >= next_write) {
		
// 		fprintf(fp_pressure,"%.3f,%f,%f,%f,%d\n", 
// 			x[13], xpa, qup2+qk2+qsp2+qll2, LVV, beat_counter);
// 		fprintf(fp_hr,"%.3f,%f\n", 
// 			x[13], sigHR);
// 		fprintf(fp_compliance,"%.3f,%f,%f\n", 
// 			x[13], sigCl, sigCr);
// 		fprintf(fp_volume,"%f,%f,%f,%f,%f,%f,%f\n",
// 			x[13], sigVll1, sigVsp, sigVk, sigVup, LVV, bv);
// 		fprintf(fp_Q,"%.3f,%f,%f,%f,%f,%f,%f\n",
// 			x[13], qli, qlo, qll1, qsp1, qk1, qup1);
// 		fprintf(fp_resistance,"%.3f,%f,%f,%f,%f\n", 
// 			x[13], sigRup, sigRsp, sigRk, sigRll1);
// 		fprintf(fp_pv,"%.3f,%f,%f\n", 
// 			x[13], xpl, LVV);
// 		next_write += dtw;
// 	}
// } 


// V2 eqns with hydrostatic bias
// void eqns(double dxdt[], int i, double x[]) 
// {
//     const double pai = 3.141592653589793;

//     // baseline compliance utk kurva C–V non-linear
//     const double Cll01 = NCLL1;
//     const double Csp0  = NCSP;
//     const double Cab0  = NCAB;

//     // ===== Hydrostatic bias per kompartemen (0 bila tilt off) =====
//     double pb_leg=0., pb_sp=0., pb_ab=0., pb_ivc=0., pb_svc=0., pb_upv=0.;
//     if (TILT_ENABLED && x[13] >= TILT_START && x[13] < TILT_END) {
//         double a = tilt_angle(x[13]);
//         pb_leg = hydrostatic_bias(H_LEG,   a);
//         pb_sp  = hydrostatic_bias(H_SPLAN, a);
//         pb_ab  = hydrostatic_bias(H_ABD,   a);
//         pb_ivc = hydrostatic_bias(H_IVC,   a);
//         pb_svc = hydrostatic_bias(H_SVC,   a);
//         pb_upv = hydrostatic_bias(H_UP_V,  a);   // optional untuk xpup/xpsup
//     }

//     // ===== Tekanan transmural untuk C–V non-linear (vena dependent) =====
//     const double dPtran_leg = xpll1 + pb_leg;   // legs
//     const double dPtran_sp  = xpsp  + pb_sp;    // splanchnic
//     const double dPtran_ab  = xpab  + pb_ab;    // abdominal

//     // kapasitas maksimum perubahan volume (literatur kamu)
//     const double dvll1max = 1000.0;
//     const double dvspmax  = 1500.0;
//     const double dvabmax  = 650.0;

//     // ---- Legs (Cll1, Vll1) ----
//     if (dPtran_leg > 0.0) {
//         double k = pai*Cll01/(2.0*dvll1max);
//         Cll1 = Cll01 / (1.0 + (k*dPtran_leg)*(k*dPtran_leg));
//         Vll1 = 2.0*dvll1max/pai * atan(k*dPtran_leg);
//     } else {
//         Cll1 = Cll01 * exp(dPtran_leg*Cll01/Vll01);
//         Vll1 = Vll01 * (exp(dPtran_leg*Cll01/Vll01) - 1.0);
//     }

//     // ---- Splanchnic (Csp, Vsp) ----
//     if (dPtran_sp > 0.0) {
//         double k = pai*Csp0/(2.0*dvspmax);
//         Csp = Csp0 / (1.0 + (k*dPtran_sp)*(k*dPtran_sp));
//         Vsp = 2.0*dvspmax/pai * atan(k*dPtran_sp);
//     } else {
//         Csp = Csp0 * exp(dPtran_sp*Csp0/Vsp0);
//         Vsp = Vsp0 * (exp(dPtran_sp*Csp0/Vsp0) - 1.0);
//     }

//     // ---- Abdominal (Cab, Vab) ----
//     if (dPtran_ab > 0.0) {
//         double k = pai*Cab0/(2.0*dvabmax);
//         Cab = Cab0 / (1.0 + (k*dPtran_ab)*(k*dPtran_ab));
//         Vab = 2.0*dvabmax/pai * atan(k*dPtran_ab);
//     } else {
//         Cab = Cab0 * exp(dPtran_ab*Cab0/Vab0);
//         Vab = Vab0 * (exp(dPtran_ab*Cab0/Vab0) - 1.0);
//     }

//     // ===== Tekanan vena efektif untuk persamaan aliran =====
//     const double xpll1_eff = xpll1 + pb_leg;
//     const double xpsp_eff  = xpsp  + pb_sp;
//     const double xpab_eff  = xpab  + pb_ab;
//     const double xpsup_eff = xpsup + pb_svc;  // SVC (bias bisa negatif saat head-up)
//     const double xpinf_eff = xpinf + pb_ivc;  // IVC (bias positif saat head-up)
//     const double xpup_eff  = xpup  + pb_upv;  // upper venous (opsional)

//     // ===== Flows (valve flags sudah diinit di initvalves) =====
//     qli  = DLI ? (xpPv - xpl)/Rli : 0.0;          // PV → LV
//     qlo  = DLO ? (xpl  - xpa)/Rlo : 0.0;          // LV → Aorta

//     qup1 = (xpa - xpup_eff)/sigRup;               // A → Upper bed
//     qup2 = DRI1 ? (xpup_eff - xpsup_eff)/Rup2 : 0.0; // Upper bed → SVC

//     qk1  = (xpa - xpk)/sigRk;                     // A → Kidney
//     qk2  = (xpk - xpab_eff)/Rk2;                  // Kidney → Abdominal vein

//     qsp1 = (xpa - xpsp_eff)/sigRsp;               // A → Splanchnic
//     qsp2 = (xpsp_eff - xpab_eff)/Rsp2;            // Splanchnic → Abdominal vein

//     qll1 = (xpa - xpll1_eff)/sigRll1;             // A → Leg
//     qll2 = DLLI ? (xpll1_eff - xpab_eff)/sigRll2 : 0.0; // Leg → Abdominal vein

//     qab  = (xpab_eff - xpinf)/Rab;                // Abd. vein → IVC

//     qsup = DRISUP ? (xpsup_eff - xpr)/Rsup : 0.0; // SVC → RA
//     qinf = DRIINF ? (xpinf_eff - xpr)/Rinf : 0.0; // IVC → RA

//     qri  = qsup + qinf;                           // total venous return (SVC+IVC) → RA

//     qro  = DRO ? (xpr - xpPa)/Rro : 0.0;          // RV → PA
//     qpv  = (xpPa - xpPv)/RPv;                     // PA → PV




//     // ===== Persamaan dinamika tekanan =====
//     dpldt   = ((ptht - xpl)*dCldt(i) + qli - qlo)/Cl(i) + dpthdt;

//     // A_TH_FRAC (0.33 di setup kamu) hanya memodulasi arteri sistemik
//     dpadt   = (qlo - (qup1 + qsp1 + qll1 + qk1))/Ca + A_TH_FRAC*dpthdt;

//     dpupdt  = (qup1 - qup2)/Cup;
//     dpkdt   = (qk1  - qk2)/Ck;
//     dpspdt  = (qsp1 - qsp2)/Csp;
//     dpll1dt = (qll1 - qll2)/Cll1;
//     dpll2dt = 1.0;  // tidak dipakai—placeholder agar kompatibel

//     dpabdt  = (qk2 + qsp2 + qll2 - qab)/Cab;

//     // SVC/IVC di rongga toraks → boleh kena dpthdt; di sini saya pertahankan hanya SVC
//     dpsupdt = (qup2 - qsup)/Csup + dpthdt;

//     // IVC (intraabdomen) → biasanya kurang sensitif pada dPth langsung; hilangkan dpthdt
//     dpinfdt = (qab - qinf)/Cinf;

//     dprdt   = ((ptht - xpr)*dCrdt(i) + qri - qro)/Cr(i) + dpthdt;
//     dpPadt  = (qro - qpv)/CPa + dpthdt;
//     dpPvdt  = (qpv - qli)/CPv + dpthdt;

//     // ===== logging berkala (sudah ada di kode kamu) =====
//     static int numchk = 0;
//     if (isave) numchk++;
//     if (x[13] >= next_write) {
//         fprintf(fp_pressure,"%.3f,%f,%f,%f,%d\n",
//                 x[13], xpa, qup2+qk2+qsp2+qll2, LVV, beat_counter);
//         fprintf(fp_hr,"%.3f,%f\n", x[13], sigHR);
//         fprintf(fp_compliance,"%.3f,%f,%f\n", x[13], sigCl, sigCr);
//         fprintf(fp_volume,"%f,%f,%f,%f,%f,%f,%f\n",
//                 x[13], sigVll1, sigVsp, sigVk, sigVup, LVV, bv);
//         fprintf(fp_Q,"%.3f,%f,%f,%f,%f,%f,%f\n",
//                 x[13], qli, qlo, qll1, qsp1, qk1, qup1);
//         fprintf(fp_resistance,"%.3f,%f,%f,%f,%f\n",
//                 x[13], sigRup, sigRsp, sigRk, sigRll1);
//         fprintf(fp_pv,"%.3f,%f,%f\n", x[13], xpl, LVV);
//         next_write += dtw;
//     }
// }


// V3 eqns with no spike in first 
// void eqns(double dxdt[], int i, double x[]) 
// {
//     const double pai = 3.141592653589793;

//     // baseline compliance utk kurva C–V non-linear
//     const double Cll01 = NCLL1;
//     const double Csp0  = NCSP;
//     const double Cab0  = NCAB;

//     // ===== Fluid shift state =====
//     static double Vloss_total = 0.0;

//     // ===== Update plasma volume shift (Heldt style) =====
//     if (TILT_ENABLED && x[13] >= TILT_START && x[13] < TILT_END) {
//         double t_rel = x[13] - TILT_START;

//         // total volume loss mengikuti eksponensial (Vmax, tau)
//         double V_target = VMAX_SHIFT * (1.0 - exp(-t_rel / TAU_SHIFT));
//         Vloss_total += (V_target - Vloss_total) * (dt_fix / TAU_SHIFT);
//     } else {
//         Vloss_total = 0.0;
//     }

//     // ===== Hitung hydrostatic head di tiap kompartemen =====
//     double alpha = tilt_angle(x[13]); // sudut tilt (deg)
//     double Ph_leg = H_LEG   * sin(deg2rad(alpha));
//     double Ph_sp  = H_SPLAN * sin(deg2rad(alpha));
//     double Ph_ab  = H_ABD   * sin(deg2rad(alpha));
//     double Ph_sum = Ph_leg + Ph_sp + Ph_ab + 1e-6; // avoid div 0

//     // ===== Distribusi volume loss ke kompartemen =====
//     double Vloss_leg = (Ph_leg / Ph_sum) * Vloss_total;
//     double Vloss_sp  = (Ph_sp  / Ph_sum) * Vloss_total;
//     double Vloss_ab  = (Ph_ab  / Ph_sum) * Vloss_total;

//     // ===== Tekanan transmural dengan koreksi volume loss =====
//     const double dPtran_leg = (xpll1 - Vloss_leg/Cll01);
//     const double dPtran_sp  = (xpsp  - Vloss_sp /Csp0);
//     const double dPtran_ab  = (xpab  - Vloss_ab /Cab0);

//     // kapasitas maksimum perubahan volume (literatur Heldt)
//     const double dvll1max = 1000.0;
//     const double dvspmax  = 1500.0;
//     const double dvabmax  = 650.0;

//     // ---- Legs (Cll1, Vll1) ----
//     if (dPtran_leg > 0.0) {
//         double k = pai*Cll01/(2.0*dvll1max);
//         Cll1 = Cll01 / (1.0 + (k*dPtran_leg)*(k*dPtran_leg));
//         Vll1 = 2.0*dvll1max/pai * atan(k*dPtran_leg);
//     } else {
//         Cll1 = Cll01 * exp(dPtran_leg*Cll01/Vll01);
//         Vll1 = Vll01 * (exp(dPtran_leg*Cll01/Vll01) - 1.0);
//     }

//     // ---- Splanchnic (Csp, Vsp) ----
//     if (dPtran_sp > 0.0) {
//         double k = pai*Csp0/(2.0*dvspmax);
//         Csp = Csp0 / (1.0 + (k*dPtran_sp)*(k*dPtran_sp));
//         Vsp = 2.0*dvspmax/pai * atan(k*dPtran_sp);
//     } else {
//         Csp = Csp0 * exp(dPtran_sp*Csp0/Vsp0);
//         Vsp = Vsp0 * (exp(dPtran_sp*Csp0/Vsp0) - 1.0);
//     }

//     // ---- Abdominal (Cab, Vab) ----
//     if (dPtran_ab > 0.0) {
//         double k = pai*Cab0/(2.0*dvabmax);
//         Cab = Cab0 / (1.0 + (k*dPtran_ab)*(k*dPtran_ab));
//         Vab = 2.0*dvabmax/pai * atan(k*dPtran_ab);
//     } else {
//         Cab = Cab0 * exp(dPtran_ab*Cab0/Vab0);
//         Vab = Vab0 * (exp(dPtran_ab*Cab0/Vab0) - 1.0);
//     }

//     // ===== Tekanan efektif untuk venous return =====
//     const double xpll1_eff = xpll1 - Vloss_leg/Cll01;
//     const double xpsp_eff  = xpsp  - Vloss_sp /Csp0;
//     const double xpab_eff  = xpab  - Vloss_ab /Cab0;

//     const double xpsup_eff = xpsup;  
//     const double xpinf_eff = xpinf;  
//     const double xpup_eff  = xpup;   

//     // ===== Flows (valve flags sudah diinit di initvalves) =====
//     qli  = DLI ? (xpPv - xpl)/Rli : 0.0;          
//     qlo  = DLO ? (xpl  - xpa)/Rlo : 0.0;          

//     // outflow arteri
//     qup1 = (xpa - xpup)/sigRup;                  
//     qk1  = (xpa - xpk)/sigRk;                     
//     qsp1 = (xpa - xpsp)/sigRsp;                  
//     qll1 = (xpa - xpll1)/sigRll1;                

//     // venous return (pakai eff)
//     qup2 = DRI1 ? (xpup_eff - xpsup_eff)/Rup2 : 0.0; 
//     qk2  = (xpk - xpab_eff)/Rk2;
//     qsp2 = (xpsp_eff - xpab_eff)/Rsp2;
//     qll2 = DLLI ? (xpll1_eff - xpab_eff)/sigRll2 : 0.0;
//     qab  = (xpab_eff - xpinf_eff)/Rab;

//     qsup = DRISUP ? (xpsup_eff - xpr)/Rsup : 0.0; 
//     qinf = DRIINF ? (xpinf_eff - xpr)/Rinf : 0.0; 
//     qri  = qsup + qinf;                          

//     qro  = DRO ? (xpr - xpPa)/Rro : 0.0;          
//     qpv  = (xpPa - xpPv)/RPv;                     

//     // ===== Persamaan dinamika tekanan =====
//     dpldt   = ((ptht - xpl)*dCldt(i) + qli - qlo)/Cl(i) + dpthdt;
//     // dpadt   = (qlo - (qup1 + qsp1 + qll1 + qk1))/Ca;
// 	dpadt   = (qlo - (qup1 + qsp1 + qll1 + qk1))/Ca + A_TH_FRAC * dpthdt;

//     dpupdt  = (qup1 - qup2)/Cup;
//     dpkdt   = (qk1  - qk2)/Ck;
//     dpspdt  = (qsp1 - qsp2)/Csp;
//     dpll1dt = (qll1 - qll2)/Cll1;
//     dpll2dt = 1.0;  

//     dpabdt  = (qk2 + qsp2 + qll2 - qab)/Cab;
//     dpsupdt = (qup2 - qsup)/Csup + dpthdt; 
//     // dpinfdt = (qab - qinf)/Cinf;           
// 	dpinfdt = (qab - qinf)/Cinf + dpthdt; 

//     dprdt   = ((ptht - xpr)*dCrdt(i) + qri - qro)/Cr(i) + dpthdt;
//     dpPadt  = (qro - qpv)/CPa + dpthdt;
//     dpPvdt  = (qpv - qli)/CPv + dpthdt;

//     // ===== logging =====
//     static int numchk = 0;
//     if (isave) numchk++;
//     if (x[13] >= next_write) {
//         fprintf(fp_pressure,"%.3f,%f,%f,%f,%d\n",
//                 x[13], xpa, qup2+qk2+qsp2+qll2, LVV, beat_counter);
//         fprintf(fp_hr,"%.3f,%f\n", x[13], sigHR);
//         fprintf(fp_compliance,"%.3f,%f,%f\n", x[13], sigCl, sigCr);
//         fprintf(fp_volume,"%f,%f,%f,%f,%f,%f,%f\n",
//                 x[13], sigVll1, sigVsp, sigVk, sigVup, LVV, bv);
//         fprintf(fp_Q,"%.3f,%f,%f,%f,%f,%f,%f\n",
//                 x[13], qli, qlo, qll1, qsp1, qk1, qup1);
//         fprintf(fp_resistance,"%.3f,%f,%f,%f,%f\n",
//                 x[13], sigRup, sigRsp, sigRk, sigRll1);
//         fprintf(fp_pv,"%.3f,%f,%f\n", x[13], xpl, LVV);
//         next_write += dtw;
//     }
// }

void eqns(double dxdt[], int i, double x[]) 
{
    const double pai  = 3.141592653589793;

    // baseline compliance utk non-linear C–V
    const double Cll01 = NCLL1;
    const double Csp0  = NCSP;
    const double Cab0  = NCAB;

    // ===== Plasma shift Heldt: V(t) & q(t) =====
    double Vloss_total = 0.0;   // [ml]
    double qloss_total = 0.0;   // [ml/s] (+ keluar intravaskular)
    heldt_plasma_RC(x[13], Vloss_total, qloss_total);

    // ===== Distribusi head → bobot kompartemen dependent =====
    double wL=0.0, wS=0.0, wA=0.0;
    head_weights(x[13], wL, wS, wA);

    // Distribusi arus kehilangan (kurangi venous return)
    const double qloss_leg = wL * qloss_total;
    const double qloss_sp  = wS * qloss_total;
    const double qloss_ab  = wA * qloss_total;

    // ===== Non-linear veins (tanpa “menyetel” P transmural langsung dg Vloss) =====
	double a = tilt_angle(x[13]);
	const double pb_leg = std::max(0.0, hydrostatic_bias(H_LEG,   a));
	const double pb_sp  = std::max(0.0, hydrostatic_bias(H_SPLAN, a));
	const double pb_ab  = std::max(0.0, hydrostatic_bias(H_ABD,   a));
    
	const double dPtran_leg = xpll1 + pb_leg;  // WAS: xpll1
	const double dPtran_sp  = xpsp  + pb_sp;   // WAS: xpsp
	const double dPtran_ab  = xpab  + pb_ab;   // WAS: xpab

    // kapasitas maksimum perubahan volume (basismu)
    const double dvll1max = 1000.0;
    const double dvspmax  = 1500.0;
    const double dvabmax  = 650.0;

    // ---- Legs (Cll1, Vll1) ----
    if (dPtran_leg > 0.0) {
        double k = pai*Cll01/(2.0*dvll1max);
        Cll1 = Cll01 / (1.0 + (k*dPtran_leg)*(k*dPtran_leg));
        Vll1 = 2.0*dvll1max/pai * atan(k*dPtran_leg);
    } else {
        Cll1 = Cll01 * exp(dPtran_leg*Cll01/Vll01);
        Vll1 = Vll01 * (exp(dPtran_leg*Cll01/Vll01) - 1.0);
    }

    // ---- Splanchnic (Csp, Vsp) ----
    if (dPtran_sp > 0.0) {
        double k = pai*Csp0/(2.0*dvspmax);
        Csp = Csp0 / (1.0 + (k*dPtran_sp)*(k*dPtran_sp));
        Vsp = 2.0*dvspmax/pai * atan(k*dPtran_sp);
    } else {
        Csp = Csp0 * exp(dPtran_sp*Csp0/Vsp0);
        Vsp = Vsp0 * (exp(dPtran_sp*Csp0/Vsp0) - 1.0);
    }

    // ---- Abdominal (Cab, Vab) ----
    if (dPtran_ab > 0.0) {
        double k = pai*Cab0/(2.0*dvabmax);
        Cab = Cab0 / (1.0 + (k*dPtran_ab)*(k*dPtran_ab));
        Vab = 2.0*dvabmax/pai * atan(k*dPtran_ab);
    } else {
        Cab = Cab0 * exp(dPtran_ab*Cab0/Vab0);
        Vab = Vab0 * (exp(dPtran_ab*Cab0/Vab0) - 1.0);
    }

    // ===== Flows (arterial outflow TANPA pbias agar DBP tidak naik artifisial) =====
    qli  = DLI ? (xpPv - xpl)/Rli : 0.0;          // PV → LV
    qlo  = DLO ? (xpl  - xpa)/Rlo : 0.0;          // LV → Aorta

    qup1 = (xpa - xpup)/sigRup;                   // A → Upper bed
    qk1  = (xpa - xpk)/sigRk;                     // A → Kidney
    qsp1 = (xpa - xpsp)/sigRsp;                   // A → Splanchnic
    qll1 = (xpa - xpll1)/sigRll1;                 // A → Leg

    // ===== Venous return baseline =====
    double qup2_b = DRI1  ? (xpup  - xpsup)/Rup2   : 0.0; // Upper bed → SVC
    double qk2_b  =         (xpk   - xpab )/Rk2;
    double qsp2_b =         (xpsp  - xpab )/Rsp2;
    double qll2_b = DLLI  ? (xpll1 - xpab )/sigRll2: 0.0;
    double qab_b  =         (xpab  - xpinf)/Rab;          // Abd. vein → IVC

    // ===== Kurangi dengan qloss yg didistribusikan =====
    qll2 = std::max(0.0, qll2_b - qloss_leg);
    qsp2 = std::max(0.0, qsp2_b - qloss_sp );
    qab  = std::max(0.0, qab_b  - qloss_ab );

    // ===== Sisa venous path ke RA =====
    qup2 = qup2_b;
    qk2  = qk2_b;

    qsup = DRISUP ? (xpsup - xpr)/Rsup : 0.0;     // SVC → RA (intrathorakal)
    qinf = DRIINF ? (xpinf - xpr)/Rinf : 0.0;     // IVC → RA (intraabdomen)
    qri  = qsup + qinf;

    qro  = DRO ? (xpr - xpPa)/Rro : 0.0;          // RV → PA
    qpv  = (xpPa - xpPv)/RPv;                     // PA → PV

    // ===== Persamaan dinamika tekanan =====
    dpldt   = ((ptht - xpl)*dCldt(i) + qli - qlo)/Cl(i) + dpthdt;

    // HILANGKAN feed-through ke aorta utk cegah spike
    dpadt   = (qlo - (qup1 + qsp1 + qll1 + qk1))/Ca;

    // Kompartemen intratorakal BOLEH pakai dpthdt; IVC jangan
    dpupdt  = (qup1 - qup2)/Cup;
    dpkdt   = (qk1  - qk2)/Ck;
    dpspdt  = (qsp1 - qsp2)/Csp;
    dpll1dt = (qll1 - qll2)/Cll1;
    dpll2dt = 1.0;

    dpabdt  = (qk2 + qsp2 + qll2 - qab)/Cab;
    dpsupdt = (qup2 - qsup)/Csup + dpthdt;  // thoracic
    dpinfdt = (qab  - qinf)/Cinf;           // NO dpthdt here (abdomen)

    dprdt   = ((ptht - xpr)*dCrdt(i) + qri - qro)/Cr(i) + dpthdt; // RA thoracic
    dpPadt  = (qro - qpv)/CPa + dpthdt;                          // PA thoracic
    dpPvdt  = (qpv - qli)/CPv + dpthdt;                          // PV thoracic

    // ===== Logging tambahan qloss & Vloss (opsional) =====
    if (isave && x[13] >= next_write) {
        fprintf(fp_pressure,"%.3f,%f,%f,%f,%d\n",
                x[13], xpa, qup2+qk2+qsp2+qll2, LVV, beat_counter);
        fprintf(fp_hr,"%.3f,%f\n", x[13], sigHR);
        fprintf(fp_compliance,"%.3f,%f,%f\n", x[13], sigCl, sigCr);
        fprintf(fp_volume,"%f,%f,%f,%f,%f,%f,%f\n",
                x[13], sigVll1, sigVsp, sigVk, sigVup, LVV, bv);
        fprintf(fp_Q,"%.3f,%f,%f,%f,%f,%f,%f,%f,%f\n",
                x[13], qli, qlo, qll1, qsp1, qk1, qup1, qloss_total, Vloss_total);
        fprintf(fp_resistance,"%.3f,%f,%f,%f,%f\n",
                x[13], sigRup, sigRsp, sigRk, sigRll1);
        fprintf(fp_pv,"%.3f,%f,%f\n", x[13], xpl, LVV);
        next_write += dtw;
    }
}



// Linear interpolation y(t) for strictly increasing t_knots
static std::vector<double> lin_interp(
    const std::vector<double>& t_knots,
    const std::vector<double>& y_knots,
    const std::vector<double>& t_out)
{
    std::vector<double> y_out(t_out.size(), NAN);
    if (t_knots.size() < 2 || t_knots.size() != y_knots.size()) return y_out;

    size_t j = 0;
    for (size_t i = 0; i < t_out.size(); ++i) {
        double t = t_out[i];
        // clamp di luar range
        if (t <= t_knots.front()) {
            y_out[i] = y_knots.front();
            continue;
        }
        if (t >= t_knots.back()) {
            y_out[i] = y_knots.back();
            continue;
        }
        while (j+1 < t_knots.size() && t_knots[j+1] < t) ++j;
        // sekarang t_knots[j] < t <= t_knots[j+1]
        double t0 = t_knots[j], t1 = t_knots[j+1];
        double y0 = y_knots[j], y1 = y_knots[j+1];
        double w  = (t - t0) / (t1 - t0);
        y_out[i]  = y0 + w * (y1 - y0);
    }
    return y_out;
}

// Tulis resampled 2 Hz ke satu CSV
static void write_resampled_csv_2hz(const std::string& path)
{
    if (g_bt_t.size() < 2) return;

    // grid waktu 2 Hz (dt = 0.5 s)
    double t0 = g_bt_t.front();
    double t1 = g_bt_t.back();
    if (t1 <= t0) return;

    std::vector<double> tgrid;
    for (double tt = t0; tt <= t1; tt += 0.5) tgrid.push_back(tt);

    // Interpolasi tiap variabel
    auto abp_i = lin_interp(g_bt_t, g_bt_abp, tgrid);
    auto cvp_i = lin_interp(g_bt_t, g_bt_cvp, tgrid);
    auto sv_i  = lin_interp(g_bt_t, g_bt_sv,  tgrid);
    auto hr_i  = lin_interp(g_bt_t, g_bt_hr,  tgrid);

    std::ofstream ofs(path.c_str());
    if (!ofs.good()) return;

    ofs << "t,ABP_avg,CVP_avg,SV,HR\n";
    for (size_t i = 0; i < tgrid.size(); ++i) {
        ofs << std::fixed
            << tgrid[i] << ","
            << abp_i[i] << ","
            << cvp_i[i] << ","
            << sv_i[i]  << ","
            << hr_i[i]  << "\n";
    }
    ofs.close();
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

