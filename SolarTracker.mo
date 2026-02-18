
model SolarTracker
  import Modelica.Constants.pi;

  parameter Real A = 1.5;
  parameter Real eta = 0.18;
  parameter Real Imax = 1000;
  parameter Real thetaFixed = 45*pi/180;
  parameter Real tau = 5;
  parameter Real w_max = 2*pi/180;

  Real thetaSun;
  Real I;
  Real thetaPanel_static;
  Real P_static;
  Real E_static(start=0);
  Real thetaPanel_target;
  Real thetaPanel_actual(start=0);
  Real P_tracking;
  Real E_tracking(start=0);

equation
  thetaSun = (pi/2)*sin(pi*time/43200);
  I = max(0, Imax*sin(pi*time/43200));

  thetaPanel_static = thetaFixed;
  P_static = max(0, eta*A*I*cos(thetaSun - thetaPanel_static));
  der(E_static) = P_static/3600;

  thetaPanel_target = thetaSun;
  der(thetaPanel_actual) = max(-w_max, min(w_max, (thetaPanel_target - thetaPanel_actual)/tau));
  P_tracking = max(0, eta*A*I*cos(thetaSun - thetaPanel_actual));
  der(E_tracking) = P_tracking/3600;

  annotation (experiment(StartTime=0, StopTime=43200, Tolerance=1e-6, Interval=60));
end SolarTracker;
