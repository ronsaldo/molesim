#ifndef MOLESIM_UTILS_HPP
#define MOLESIM_UTILS_HPP

#include <time.h>

// TODO: Use a performance counter in Windows.
inline double
getCurrentTimeMicroseconds()
{
    struct timespec ts;
    if(clock_gettime(CLOCK_MONOTONIC, &ts) < 0)
        return 0.0;

    return ts.tv_sec*1000000.0 + ts.tv_nsec / 1000.0;

}
#endif //MOLESIM_UTILS_HPP
