clear; clc; close all; 

%Define rocket parameters
m_dry = 10;
m_prop = 20;
m0 = m_dry + m_prop; %Total mass

%Engine parameters
Thrust = 2000; % thrust (N)
Isp = 220;  % specific impulse (s)  %modeling a solid rocket 
g0= 9.81; % standard gravity (m/s^2)

mdot = Thrust/ (Isp * g0);  % mass flow rate (kg/s
t_burn = m_prop / mdot;     % burn duration (s)

% Aerodynamic parameters
Cd  = 0.4;    % drag coefficient
A   = 0.02;   % cross sectional area (m^2)

% Atmosphere parameters
rho0 = 1.225;  % sea level air density (kg/m^3)
H    = 8500;   % scale height (m)

% Initial conditions
y0 = [0; 0];  % [altitude (m); velocity (m/s)]
t_span = [0, 400];  % simulate for 400 seconds

%ODE45 Call 
opts = odeset('Events', @ground_event);
[t, y] = ode45(@(t,y) eom(t, y, Thrust, mdot, m0, m_dry, t_burn, Cd, A, rho0, H, g0), t_span, y0, opts);
% Extract results
altitude = y(:, 1);   % first column = altitude
velocity = y(:, 2);   % second column = velocity

function dydt = eom(t, y, Thrust, mdot, m0, m_dry, t_burn, Cd, A, rho0, H, g0)

    h = y(1); %Altitude
    v = y(2); %Velocity
    
    
    %Mass varies during burn (Tsiolkovsky)
    if t <= t_burn
        m  = m0 - mdot * t;
        Ft = Thrust;
    else
        m  = m_dry;
        Ft = 0;
    end
     
    % Gravity
    Re = 6.371e6;
    g  = g0 * (Re / (Re + h))^2;
    
    % Air density at current altitude
    rho_h = rho0 * exp(-h / H);
    
    % Drag force
    Fd = 0.5 * rho_h * v * abs(v) * Cd * A;
    
    % Acceleration (Newton's 2nd law)
    a = (Ft - Fd) / m - g;
    
    dydt = [v; a];
end 

function [val, isterminal, direction] = ground_event(~, y)
val = y(1);
isterminal = 1;
direction = -1;
end

acceleration = gradient(velocity, t);
acceleration_g =acceleration / g0;

figure;
subplot(3,1,1);
plot (t, altitude/1000)
xlabel('Time (s)');
ylabel ('Altitude(km)');
title('Altitude vs Time')
grid on;
xline(t_burn, '--r', 'Burnout');

subplot(3,1,2);
plot(t, velocity)
xlabel('Time (s)');
ylabel ('Velocity(m/s)');
title('Velocity vs Time')
grid on;
xline(t_burn, '--r', 'Burnout');

subplot(3,1,3);
plot(t, acceleration_g);
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('Acceleration vs Time');
grid on;
xline(t_burn, '--r', 'Burnout');

sgtitle('Rocket Flight Dynamics Simulation');

fprintf('Max altitude: %.2f km\n', max(altitude)/1000);
fprintf('Max velocity: %.2f m/s\n', max(velocity));
fprintf('Flight time: %.2f s\n', t(end));