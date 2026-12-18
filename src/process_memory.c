#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic push
# pragma clang diagnostic ignored "-Wunknown-warning-option"
#endif
#include <R.h>
#include <Rinternals.h>
#if defined(__APPLE__) && defined(__clang__)
# pragma clang diagnostic pop
#endif

#ifndef _WIN32
# include <sys/resource.h>
#endif
#ifdef __APPLE__
# include <mach/mach.h>
#endif

/* RSS for the R process only. GNU time and scheduler accounting cover their
 * own process/job boundaries, including external predictor processes. */
SEXP neo_process_memory(void)
{
    double current = NA_REAL, peak = NA_REAL;
#ifndef _WIN32
    struct rusage usage;
    if (!getrusage(RUSAGE_SELF, &usage))
        peak = (double) usage.ru_maxrss;
#endif
#ifdef __APPLE__
    if (R_FINITE(peak))
        peak /= 1024.0;
    mach_task_basic_info_data_t task;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t) &task, &count) == KERN_SUCCESS)
        current = (double) task.resident_size / 1024.0;
#endif
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 2));
    REAL(out)[0] = current;
    REAL(out)[1] = peak;
    UNPROTECT(1);
    return out;
}
