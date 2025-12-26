#include "circ_bench.hpp"

#include <types/cellmodels/lumped_systemic.hpp>

#include <types/solvers/forwardeulersolver.hpp>

#include <functions/inputoutput.hpp>
#include <functions/helper_cvode.hpp>
#include <functions/helper_math.hpp>
#include <types/cml_consts.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <string>

#include <cvode/cvode.h>

using std::map;
using std::pair;
using std::string;

std::vector<std::vector<DataPoint>> circ_bench(const Parameter *p_param, double Rsas, double Csas, double Lsas, double Rsat, double Csat, double Lsat, double Rsar, double Rscp, double Rsvn, double Csvn, double Elvmax, double Elvmin, double meanABP, double sys_time, double dias_time, bool saved_flag)
{
    const double bcl = p_param->bcl;
    const short pace_max = p_param->pace_max;
    const short solver_type = p_param->solver_type;
    const char *user_name = p_param->user_name;
    const double dt = p_param->dt;
    const double dtw = p_param->dtw;

    Cellmodel *p_cell = new lumped_systemic();
    p_cell->initConsts();
    p_cell->CONSTANTS[10] = bcl;
    p_cell->CONSTANTS[17] = Rsas;
    p_cell->CONSTANTS[18] = Csas;
    p_cell->CONSTANTS[19] = Lsas;
    p_cell->CONSTANTS[22] = Rsat;
    p_cell->CONSTANTS[23] = Csat;
    p_cell->CONSTANTS[24] = Lsat;
    p_cell->CONSTANTS[27] = Rsar;
    p_cell->CONSTANTS[28] = Rscp;
    p_cell->CONSTANTS[29] = Rsvn;
    p_cell->CONSTANTS[30] = Csvn;
    p_cell->CONSTANTS[8] = Elvmax;
    p_cell->CONSTANTS[9] = Elvmin;
    p_cell->STATES[0] = 100;
    p_cell->STATES[3] = 100;

    // Sahoo et al dynamic sistolic time
    // p_cell->CONSTANTS[11] = sys_time - (3*0.008);
    // p_cell->CONSTANTS[12] = sys_time/2 + (3*0.008);

    
    p_cell->CONSTANTS[11] = sys_time;
    p_cell->CONSTANTS[12] = dias_time - sys_time;

    // p_cell->CONSTANTS[11] = 0.43;
    // p_cell->CONSTANTS[12] = 0.9;

    FILE* fp_time_series = nullptr,
        * fp_time_series_last_pace = nullptr,
        * fp_elastance = nullptr,
        * fp_elastance_last_pace = nullptr,
        * fp_volume = nullptr,
        * fp_volume_last_pace = nullptr,
        * fp_resistance = nullptr,
        * fp_valve_flow_rate = nullptr,
        * fp_last_states = nullptr;


    if (saved_flag != 0) {
        char buffer[255];
        snprintf(buffer, sizeof(buffer), "time_series_%s.csv", user_name);
        fp_time_series = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "elastance.csv");
        fp_elastance = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "elastance_last_pace.csv");
        fp_elastance_last_pace = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "last_states_%hdpaces_%s_%s.dat", pace_max, "systemic", user_name);
        fp_last_states = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "time_series_last_pace_%s.csv", user_name);
        fp_time_series_last_pace = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "resistance.csv");
        fp_resistance = fopen( buffer, "w" );

        snprintf(buffer, sizeof(buffer), "valve_flow_rate.csv");
        fp_valve_flow_rate = fopen( buffer, "w" );

        snprintf(buffer, sizeof(buffer), "volume.csv");
        fp_volume = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "volume_last_pace.csv");
        fp_volume_last_pace = fopen(buffer, "w");


        if (!fp_time_series || !fp_volume || !fp_volume_last_pace || !fp_elastance || !fp_last_states || !fp_time_series_last_pace || !fp_resistance || !fp_valve_flow_rate) {
            std::cerr << "File open error! Disabling saved_flag.\n";
            saved_flag = false;
        } else {
            fprintf(fp_elastance, "Time,EVentricle,EAtrium\n");
            fprintf(fp_elastance_last_pace, "Time,EVentricle,EAtrium\n");
            fprintf(fp_time_series, "Time(second),Pressure_in(TempRLC),Volume(TempCDv),Volume(TempCDa),Pressure_in(TempRLC),Q_out(TempRLC),Q_out(TempRLC),Pressure_in(TempRC)\n");
            fprintf(fp_time_series_last_pace, "Time(second),Value\n");     
            fprintf(fp_resistance,"%s,%s,%s\n", "Time","aortic_resistance","mitral_resistance");
            fprintf(fp_valve_flow_rate,"%s,%s,%s\n", "Time","aortic","mitral");
            fprintf(fp_volume, "Time(second),Pressure(lv),Volume(lv),Pressure(la),Volume(la)\n");
            fprintf(fp_volume_last_pace, "Time(second),Pressure(lv),Volume(lv),Pressure(la),Volume(la)\n");
   
        }
    }

    CVodeSolverData *p_cvode = nullptr;
    if (solver_type == 1) {
        p_cvode = new CVodeSolverData();
        init_cvode_circ(p_cvode, p_cell, 0.0, dt);
    }

    std::vector<DataPoint> raw_last_pace_data;  // Raw simulation values during last pacing
    std::vector<DataPoint> last_pace_data;      // Final aligned version (to return)

    double tcurr = 0.0;
    short pace_count = 0;
    long icount = 0;
    long imax = static_cast<long>((pace_max * bcl) / dt);
    short idx;

    double next_print_time = dtw;

    std::vector<std::vector<DataPoint>> pace_data(pace_max);

    while (icount < imax) {

        // begin of computation loop
    // compute and solving part
    // and execute the function
    // when reaching end of the cycle.
    //
    // Different solver_type has different
    // method of calling computeRates().
        if (solver_type == 0) {
            p_cell->computeRates(tcurr, p_cell->CONSTANTS, p_cell->RATES, p_cell->STATES, p_cell->ALGEBRAIC);
            solveEuler(dt, p_cell);
            tcurr += dt;
        } else if (solver_type == 1) {
          if (solve_cvode(p_cvode, p_cell, tcurr + dt, &tcurr) != 0) {
            std::cerr << "CVODE failed at t = " << tcurr << ". Returning empty result.\n";
            if (p_cvode) { clean_cvode(p_cvode); delete p_cvode; }
            delete p_cell;
            return {}; // return empty vector immediately
        }
        
        }

        if (floor(tcurr / bcl) != pace_count) pace_count++;

        if (saved_flag != 0 && tcurr >= next_print_time) {
        
            fprintf( fp_time_series, "%.4lf,", tcurr);
            for(idx = 0; idx < p_cell->states_size-1; idx++) fprintf(fp_time_series, "%lf,", p_cell->STATES[idx]);
            fprintf(fp_time_series, "%lf\n", p_cell->STATES[idx]);
            fprintf( fp_elastance, "%.4lf,%lf,%lf\n", tcurr, p_cell->ALGEBRAIC[2], p_cell->ALGEBRAIC[8]);
            fprintf( fp_resistance, "%.4lf,%lf,%lf\n", tcurr, p_cell->ALGEBRAIC[17], p_cell->ALGEBRAIC[18]);
            fprintf( fp_valve_flow_rate, "%.4lf,%lf,%lf\n", tcurr, p_cell->ALGEBRAIC[5], p_cell->ALGEBRAIC[11]);
            fprintf( fp_volume, "%.4lf,%lf,%lf,%f,%f\n", tcurr, p_cell->ALGEBRAIC[3], p_cell->STATES[1],  p_cell->ALGEBRAIC[9], p_cell->STATES[2]);
            
            if(pace_count == pace_max-1){
                fprintf( fp_time_series_last_pace, "%.4lf,", tcurr);
                for(idx = 0; idx < p_cell->states_size-1; idx++) fprintf(fp_time_series_last_pace, "%lf,", p_cell->STATES[idx]);
                fprintf(fp_time_series_last_pace, "%lf\n", p_cell->STATES[idx]);
                fprintf( fp_elastance_last_pace, "%.4lf,%lf,%lf\n", tcurr, p_cell->ALGEBRAIC[2], p_cell->ALGEBRAIC[8]);
                fprintf( fp_volume_last_pace, "%.4lf,%lf,%lf,%f,%f\n", tcurr, p_cell->ALGEBRAIC[3], p_cell->STATES[1],  p_cell->ALGEBRAIC[9], p_cell->STATES[2]);
            
            }
        }

        if (pace_count < pace_max) {

            pace_data[pace_count].push_back({std::round(tcurr * 1000.0) / 1000.0, p_cell->STATES[0]});
        }

        // Collect raw last pacing data
        if (pace_count >= pace_max - 2) {
            raw_last_pace_data.push_back({std::round(tcurr * 1000.0) / 1000.0, p_cell->STATES[0]}); // 0 for Psas and 3 for Psat
        }
        icount++;
    }

    if (p_cvode) {
        clean_cvode(p_cvode);
        delete p_cvode;
    }

    
    if (saved_flag) {
        fclose(fp_last_states);
        fclose(fp_time_series);
        fclose(fp_time_series_last_pace);
        fclose(fp_elastance);
        fclose(fp_elastance_last_pace);
        fclose(fp_resistance);
        fclose(fp_valve_flow_rate);
        fclose(fp_volume);
        fclose(fp_volume_last_pace);
    }

    delete p_cell;

    // return last_pace_data;
    return pace_data;
}

void end_of_cycle_funct(short *pace_count)
{
  *pace_count += 1;
}
