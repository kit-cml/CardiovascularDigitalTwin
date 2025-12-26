#include "circ_bench.hpp"
#include <vector>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <functions/inputoutput.hpp>
#include <types/cml_consts.hpp>
#include <R.h>
#include <Rinternals.h>

extern "C" SEXP run_circ_bench(SEXP param_path_sexp, 
                                SEXP rsas_sexp, 
                                SEXP csas_sexp,
                                SEXP lsas_sexp, 
                                SEXP rsat_sexp, 
                                SEXP csat_sexp,                                 
                                SEXP lsat_sexp, 
                                SEXP rsar_sexp,
                                SEXP rscp_sexp,
                                SEXP rsvn_sexp,
                                SEXP csvn_sexp,
                                SEXP emax_sexp,
                                SEXP emin_sexp,
                                SEXP bcl_sexp, 
                                SEXP sys_time_sexp,
                                SEXP dias_time_sexp,
                                SEXP saved_flag_sexp) {
    const char* param_path = CHAR(STRING_ELT(param_path_sexp, 0));
    double bcl = REAL(bcl_sexp)[0];
    // bool saved_flag = LOGICAL(saved_flag_sexp);
    bool saved_flag = LOGICAL(saved_flag_sexp)[0] != 0;
    double sys_time = REAL(sys_time_sexp)[0];
    double dias_time = REAL(dias_time_sexp)[0];

    double Rsas = REAL(rsas_sexp)[0]; 
    double Csas = REAL(csas_sexp)[0]; 
    double Lsas = REAL(lsas_sexp)[0];
    double Rsat = REAL(rsat_sexp)[0];
    double Csat = REAL(csat_sexp)[0];
    double Lsat = REAL(lsat_sexp)[0];
    double Rsar = REAL(rsar_sexp)[0];
    double Rscp = REAL(rscp_sexp)[0];
    double Rsvn = REAL(rsvn_sexp)[0];
    double Csvn = REAL(csvn_sexp)[0];
    double Elvmax = REAL(emax_sexp)[0];
    double Elvmin = REAL(emin_sexp)[0];
    double meanABP = 100.;

    const char* argv[] = {"rwrapper", "-input_deck", param_path};
    int argc = 3;

    Parameter* p_param = new Parameter();
    p_param->init();
    assign_params(&argc, const_cast<char**>(argv), p_param);
    p_param -> bcl = bcl;


    std::vector<std::vector<DataPoint>> all_pace_data = circ_bench(p_param, Rsas, Csas, Lsas, Rsat, Csat, Lsat, Rsar,  Rscp,  Rsvn,  Csvn, Elvmax, Elvmin,meanABP, sys_time, dias_time, saved_flag);
    SEXP result = PROTECT(allocVector(VECSXP, all_pace_data.size()));
    for (size_t i = 0; i < all_pace_data.size(); ++i) {
        const auto& pace = all_pace_data[i];
        int n = pace.size();

        SEXP df = PROTECT(allocVector(VECSXP, 2));
        SEXP times = PROTECT(allocVector(REALSXP, n));
        SEXP values = PROTECT(allocVector(REALSXP, n));

        for (int j = 0; j < n; ++j) {
            REAL(times)[j] = pace[j].time;
            REAL(values)[j] = pace[j].value;
        }

        SET_VECTOR_ELT(df, 0, times);
        SET_VECTOR_ELT(df, 1, values);

        SET_VECTOR_ELT(result, i, df);
        UNPROTECT(3);
    }

    UNPROTECT(1);

    delete p_param;
    return result;
}

