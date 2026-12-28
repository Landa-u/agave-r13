/*
This file is part of Agave software.

Cite as follows:
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#ifndef AGV_TIME_H
#define AGV_TIME_H

#include <chrono>
#include <string>

class Time
{
  public:
    Time(void);

    void Start(void);
    double Seconds(void) const;
    double Milliseconds(void) const;
    double Minutes(void) const;
    std::string Human(void) const;

  protected:
    std::chrono::steady_clock::time_point ref_time;
};

#endif // AGV_TIME_H
