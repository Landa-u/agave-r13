/*
This file is part of Agave software.

Cite as follows:
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#include <iomanip>
#include <sstream>
#include <Time.h>

Time::Time()
{
  Start();
}

void Time::Start()
{
  ref_time=std::chrono::steady_clock::now();
}

double Time::Seconds() const
{
  const std::chrono::duration<double> elapsed=
      std::chrono::steady_clock::now()-ref_time;
  return elapsed.count();
}

double Time::Milliseconds() const
{
  return 1000.0*Seconds();
}

double Time::Minutes() const
{
  return Seconds()/60.0;
}

std::string Time::Human() const
{
  const double seconds=Seconds();
  std::ostringstream out;
  out.setf(std::ios::fixed);
  if (seconds<1.0)
    out << std::setprecision(3) << 1000.0*seconds << " ms";
  else if (seconds<60.0)
    out << std::setprecision(3) << seconds << " s";
  else
    out << std::setprecision(3) << seconds << " s ("
        << seconds/60.0 << " min)";
  return out.str();
}
