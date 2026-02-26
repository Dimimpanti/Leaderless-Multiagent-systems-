function plot_ev_pv()
% Πλοτάρει το μέτρο του e_v και την προδιαγεγραμμένη τροχιά ρ_v(t)
% χωρίς να πειράζει τον κώδικα του problem1/main.

%% Ίδιες ρυθμίσεις με το problem1

A = [0 1 0 1;
     1 0 1 0;
     0 1 0 1;
     1 0 1 0];

L = diag(sum(A,2)) - A;

% Παράμετροι observer/controller για v
rv_inf = 1e-3;
rv_0   = 3;
tv     = 4.5;

% Παράμετροι για s (χρειάζονται μέσα στο main_ev)
rs_inf = 6*1e-4;
rs_0   = 15;
ts     = 6;

tspan  = [0 10];

% Reduced Laplacian & προβολές
Proj = buildReducedLaplacian(L, 2);

% Αρχικές συνθήκες (ίδιες με problem1)
q0    = [11*pi/18; 21*pi/36; 5*pi/9; 4*pi/9; 5*pi/12; 13*pi/36; 19*pi/36; pi/2];
v0    = zeros(8,1);
vhat0 = [-0.1; 0.2; -0.1; 0.2; 0.3; -0.1; -0.1; -0.3];

y0 = [q0; v0; vhat0];

options = odeset('RelTol',1e-9, 'AbsTol',1e-9);

%% Προσομοίωση (ίδια δυναμική με main, αλλά σε τοπική main_ev)
[t,res] = ode15s(@(t,y) main_ev(t,y,rv_inf,rv_0,tv,rs_inf,rs_0,ts,Proj), ...
                 tspan, y0, options);

times = length(t);
ev_norm = zeros(times,1);
rv_profile = zeros(times,1);

for i = 1:times
    yi   = res(i,:).';
    q_i  = yi(1:8);
    v_i  = yi(9:16);
    vh_i = yi(17:24);

    % Προβολές στον μειωμένο χώρο
    x_r    = projectVector(Proj, q_i);    %#ok<NASGU> % δεν χρειάζεται εδώ
    v_r    = projectVector(Proj, v_i);    %#ok<NASGU>
    vhat_r = projectVector(Proj, vh_i);

    % Σφάλμα ev όπως στο problem1/main:
    Lbar  = Proj.reducedLaplacian;
    KronL = kron(Lbar, eye(2));
    ev_r  = KronL * vhat_r;      % 6x1

    % Πλήρης χώρος (8x1)
    ev_full = Proj.KQT * ev_r;

    % Νόρμα 2 του e_v
    ev_norm(i) = norm(ev_full, 2);

    % ρ_v(t) (ίδια συνάρτηση με αυτή που χρησιμοποιείς για Rv_scalar)
    if t(i) < tv
        rv_profile(i) = (2*(rv_0 - rv_inf)/(tv^3))*t(i)^3 ...
                        - 1.5*tv*(2*(rv_0 - rv_inf)/(tv^3))*t(i)^2 ...
                        + rv_0;
    else
        rv_profile(i) = rv_inf;
    end
end

%% Plot ρ_v(t) και ||e_v(t)||

figure('Name','\rho_v(t) vs e_v(t)');
yyaxis left
p1 = plot(t, rv_profile, 'LineWidth', 2);
grid on; hold on;
ylabel('$\rho_v(t)$','Interpreter','latex','Color','k');
axL = gca; axL.YColor = 'k'; axL.XColor = 'k';

yyaxis right
p2 = plot(t, ev_norm, 'LineWidth', 1.6);
ylabel(' ','Interpreter','latex','Color','k');
axR = gca; axR.YColor = 'k'; axR.XColor = 'k';

xlabel('$t$ [s]','Interpreter','latex','Color','k');
title('$\rho_v$ and $e_v$ over time','Interpreter','latex');
legend([p1 p2], '$\rho_v(t)$', ...
       'Interpreter','latex','Location','best');
box on;

end


%% Τοπική main_ev: ΙΔΙΑ με τη main του problem1, αλλά σε ξεχωριστό αρχείο
function dy = main_ev(t,y,rv_inf,rv_0,tv,rs_inf,rs_0,ts,Proj)

% thesi , taxythta , ektimhsh twn 4wn praktorw
q    = y(1:8);
v    = y(9:16);
vhat = y(17:24);

Kv    = 2;
gamma = 15;   % ίδια τιμή με την main στο problem1

% Κέρδος Ks στον μειωμένο χώρο
Ks = Proj.KQ * diag([46 46 65 78 78 93 54 70]) * Proj.KQT;

% Προβολή στον μειωμένο χωρο
x_r    = projectVector(Proj, q);
v_r    = projectVector(Proj, v);
vhat_r = projectVector(Proj, vhat);

%  Rv
if (t < tv)
    R1(1,1) = (2*(rv_0 - rv_inf)/(tv^3))*t^3 - 1.5*tv*(2*(rv_0 - rv_inf)/(tv^3))*t^2 + rv_0;
    R1(1,2) = R1(1,1);
    R1(2,1) = R1(1,1);
    R1(2,2) = R1(1,1);
    R1(3,1) = R1(1,1);
    R1(3,2) = R1(1,1);
    R1(4,1) = R1(1,1);
    R1(4,2) = R1(1,1);
else
    R1(1,1) = rv_inf;
    R1(1,2) = rv_inf;
    R1(2,1) = rv_inf;
    R1(2,2) = rv_inf;
    R1(3,1) = rv_inf;
    R1(3,2) = rv_inf;
    R1(4,1) = rv_inf;
    R1(4,2) = rv_inf;
end
R1 = diag([ R1(1,1)  R1(1,2)  R1(2,1)  R1(2,2)  R1(3,1)  R1(3,2)  R1(4,1)  R1(4,2) ]);
Rv = Proj.KQ * R1 * Proj.KQT;   % 6x6 στο μειωμένο χώρο

% Rs
if (t < ts)
    R2(1,1) = (2*(rs_0 - rs_inf)/(ts^3))*t^3 - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3))*t^2 + rs_0;
    R2(1,2) = R2(1,1);
    R2(2,1) = R2(1,1);
    R2(2,2) = R2(1,1);
    R2(3,1) = R2(1,1);
    R2(3,2) = R2(1,1);
    R2(4,1) = R2(1,1);
    R2(4,2) = R2(1,1);
else
    R2(1,1) = rs_inf;
    R2(1,2) = rs_inf;
    R2(2,1) = rs_inf;
    R2(2,2) = rs_inf;
    R2(3,1) = rs_inf;
    R2(3,2) = rs_inf;
    R2(4,1) = rs_inf;
    R2(4,2) = rs_inf;
end
R2 = diag([ R2(1,1)  R2(1,2)  R2(2,1)  R2(2,2)  R2(3,1)  R2(3,2)  R2(4,1)  R2(4,2) ]);
Rs = Proj.KQ * R2 * Proj.KQT;   % 6x6 στο μειωμένο χώρο

% Σφάλματα στον μειωμένο χώρο
Lbar  = Proj.reducedLaplacian;
KronL = kron(Lbar, eye(2));
ex = KronL * x_r;
ev = KronL * vhat_r;
es = v_r - vhat_r + gamma*ex;

xi1 = Rv \ ev;
xi2 = Rs \ es;

epsilon1 = zeros(6,1);
epsilon2 = zeros(6,1);
r1       = zeros(6,6);
r2       = zeros(6,6);

for i = 1:6
    epsilon1(i) = log((1 + xi1(i))/(1 - xi1(i)));
    r1(i,i)     = 2 / ((1 - xi1(i)^2) * Rv(i,i));
    epsilon2(i) = log((1 + xi2(i))/(1 - xi2(i)));
    r2(i,i)     = 2 / ((1 - xi2(i)^2) * Rs(i,i));
end

u_r     = -Ks * r2 * epsilon2;   % 6x1
dvhat_r = -Kv * r1 * epsilon1;   % 6x1
dv_hat  = Proj.KQT * dvhat_r;

% Προβολή πίσω στον πλήρη χωρο
u  = Proj.KQT * u_r;

% Διαταραχές (8×1)
if t > 2 && t < 3
    d =  [2.5*sin(30*pi*t);  2.5*sin(40*pi*t);
          2*sin(40*pi*t);    2.5*cos(30*pi*t);
          2.5*cos(40*pi*t);  2*sin(20*pi*t);
          2*cos(30*pi*t);    2.5*sin(40*pi*t)];
else
    d = zeros(8,1);
end

dy = zeros(24,1);

dy(1:8) = v;

% ----------------------- Agent 1 -----------------------
Iz1=0.96; Iz2=0.81; m1=0.2; m2=0.1; l1=0.5; l2=0.4; g=9.81; k1=1; k2=1;
c1  = cos(y(1)); c12 = cos(y(1)+y(2)); s2  = sin(y(2)); c2  = cos(y(2));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(10) + k1,   -c*(y(9)+y(10));
          c*y(9),          k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(9:10) = M \ ( u(1:2) + d(1:2) - C1*[y(9); y(10)] - G1 );

% ----------------------- Agent 2 -----------------------
Iz1=0.6; Iz2=1.1; m1=0.12; m2=0.24; l1=0.3; l2=0.6; g=9.81; k1=0.6; k2=1.1;
c1  = cos(y(3)); c12 = cos(y(3)+y(4)); s2  = sin(y(4)); c2  = cos(y(4));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(12) + k1,   -c*(y(11)+y(12));
          c*y(11),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(11:12) = M \ ( u(3:4) + d(3:4) - C1*[y(11); y(12)] - G1 );

% ----------------------- Agent 3 -----------------------
Iz1=0.8; Iz2=0.6; m1=0.16; m2=0.12; l1=0.4; l2=0.3; g=9.81; k1=0.8; k2=0.6;
c1  = cos(y(5)); c12 = cos(y(5)+y(6)); s2  = sin(y(6)); c2  = cos(y(6));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(14) + k1,   -c*(y(13)+y(14));
          c*y(13),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(13:14) = M \ ( u(5:6) + d(5:6) - C1*[y(13); y(14)] - G1 );

% ----------------------- Agent 4 -----------------------
Iz1=1.1; Iz2=0.8; m1=0.24; m2=0.16; l1=0.6; l2=0.4; g=9.81; k1=1.1; k2=0.8;
c1  = cos(y(7)); c12 = cos(y(7)+y(8)); s2  = sin(y(8)); c2  = cos(y(8));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(16) + k1,   -c*(y(15)+y(16));
          c*y(15),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(15:16) = M \ ( u(7:8) + d(7:8) - C1*[y(15); y(16)] - G1 );

dy(17:24) = dv_hat;

end
