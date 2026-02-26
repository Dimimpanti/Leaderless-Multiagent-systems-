function result = problem15agents()
% 1o πρόβλημα – 5 πράκτορες, 2 DOF ο καθένας

% Πίνακας γειτνίασης (5-κόμβος δακτύλιος) και Laplacian 
A = [0 1 0 0 1;
     1 0 1 0 0;
     0 1 0 1 0;
     0 0 1 0 1;
     1 0 0 1 0];

%{
% εναλλακτικό παράδειγμα (κρατημένο ως σχόλιο)
A = [0 1 0 0 0;   % κόμβος 1 λαμβάνει από 2
     0 0 0 0 0;   % κόμβος 2 δεν λαμβάνει
     0 1 0 0 0;   % κόμβος 3 λαμβάνει από 2
     1 0 1 0 0;   % κόμβος 4 λαμβάνει από 1 και 3
     0 0 0 0 0];  % κόμβος 5
%}

L = diag(sum(A,2)) - A;  

M = 2;   % αρθρώσεις ανά πράκτορα

% Παράμετροι observer/controller 
rv_inf = 1e-3; 
rv_0   = 3; 
tv     = 4.5;

rs_inf = 6*1e-4; 
rs_0   = 15; 
ts     = 6;

gamma = 15;  

tspan  = [0 10];

Proj = buildReducedLaplacian(L, 2); % reduced Laplacian (Lbar) & KQ,KQT

% Αρχικές (ΠΛΗΡΗΣ χώρος 10×1)
q0 = [11*pi/18; 21*pi/36; ...   % agent 1 (2 DOF)
      5*pi/9;   4*pi/9;         % agent 2
      5*pi/12;  13*pi/36;       % agent 3
      19*pi/36; pi/2;           % agent 4
      19*pi/36; pi/2];          % agent 5 (ίδιες με agent 4 για απλότητα)

v0    = zeros(10,1);

vhat0 = [ -0.1;  0.2;   ...     % agent 1
          -0.1;  0.2;   ...     % agent 2
           0.3; -0.1;   ...     % agent 3
          -0.1; -0.3;   ...     % agent 4
          -0.2;  0.1];          % agent 5

% y0 στον πλήρη χώρο (q,v,vhat)
y0 = [q0; v0; vhat0];

options = odeset('RelTol',1e-9, 'AbsTol',1e-9);
[t,res] = ode15s(@(t,y) main(t,y,rv_inf,rv_0,tv,rs_inf,rs_0,ts,Proj), tspan, y0, options);

result = [t , res];

% Αποτελέσματα (πλήρης χώρος)
q    = res(:,1:10);        % θέσεις 10×1
v    = res(:,11:20);       % ταχύτητες 10×1
vhat = res(:,21:30);       % εκτίμηση 10×1

% υπολογισμός σφαλμάτων & ελέγχου u(t) 
times = length(t);

% Κέρδος Ks στον πλήρη χώρο (10×10)
Ks_full_diag = [46 46 65 78 78 93 54 70 54 70];  % τελευταίος πράκτορας ~ ίδιος με 4ο
Ks = Proj.KQ * diag(Ks_full_diag) * Proj.KQT;    % (8×10)*(10×10)*(10×8) = 8×8

Kv = 2;                      % ίδιο με το main()

% Προκαταρκτικό για διαστάσεις μειωμένου χώρου
n_red = size(Proj.KQ,1);     % = 2*(N-1) = 8 για 5 πράκτορες

for i = 1:times

    yi   = res(i,:).';
    q_i  = yi(1:10);
    v_i  = yi(11:20);
    vh_i = yi(21:30);

    % Προβολές στον μειωμένο χώρο των αποτελεσμάτων της ODE
    x_r    = projectVector(Proj, q_i);
    v_r    = projectVector(Proj, v_i);
    vhat_r = projectVector(Proj, vh_i);

    %  Rs στο πλήρη χώρο (10×10)
    if t(i) < ts
        R22_scalar = (2*(rs_0 - rs_inf)/(ts^3))*t(i)^3 ...
                     - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3))*t(i)^2 + rs_0;
        R2 = R22_scalar * eye(10);
        rs_profile(i) = R22_scalar;   % ρs(t) (scalar)
    else
        R2 = rs_inf * eye(10);
        rs_profile(i) = rs_inf;
    end

    Rs = Proj.KQ * R2 * Proj.KQT;     % 8x8

    % Σφάλματα στον μειωμένο χώρο
    Lbar  = Proj.reducedLaplacian;
    KronL = kron(Lbar, eye(2));
    ex_r  = KronL * x_r;
    ev_r  = KronL * vhat_r;           % όπως στη main
    es_r  = v_r - vhat_r + gamma*ex_r;

    % Προβολή σφαλμάτων στον πλήρη χώρο
    ex2 = Proj.KQT * ex_r;            % 10x1
    ev2 = Proj.KQT * ev_r;            % 10x1
    es2 = Proj.KQT * es_r;            % 10x1

    % Αποθήκευση για plots
    es_totall(i,:) = es2.';       
    ex_total(i,:)  = ex2.';
    ev_total(i,:)  = ev2.';

    es_norm_r(i) = norm(es2, 2);      

    % Υπολογισμός u(t) 
    xi2 = Rs \ es_r;                  % 8x1

    epsilon2 = zeros(n_red,1);
    r2       = zeros(n_red,n_red);
    for j = 1:n_red
        epsilon2(j) = log((1 + xi2(j)) / (1 - xi2(j)));
        r2(j,j)     = 2 / ((1 - xi2(j)^2) * Rs(j,j));
    end
    
    u_r = -Ks * r2 * epsilon2;        % 8x1
    u   = Proj.KQT * u_r;             % 10x1 (πλήρης χώρος)
    u_total(i,:) = u.';

    
    % Rv (στον ίδιο χρονισμό με main)
    if t(i) < tv
        Rv_scalar = (2*(rv_0 - rv_inf)/(tv^3))*t(i)^3 ...
                    - 1.5*tv*(2*(rv_0 - rv_inf)/(tv^3))*t(i)^2 + rv_0;
    else
        Rv_scalar = rv_inf;
    end
    R1 = Rv_scalar * eye(10);
    Rv = Proj.KQ * R1 * Proj.KQT;     % 8x8

    xi1 = Rv \ ev_r;
    epsilon1 = zeros(n_red,1);
    r1 = zeros(n_red,n_red);
    for j = 1:n_red
        epsilon1(j) = log((1 + xi1(j))/(1 - xi1(j)));
        r1(j,j)     = 2 / ((1 - xi1(j)^2) * Rv(j,j));
    end

    dvhat_r = -Kv * r1 * epsilon1;      % 8x1
    dv_hat  = Proj.KQT * dvhat_r;       % 10x1 στον πλήρη χώρο
    dv_hat_total(i,:) = dv_hat.';       % αποθήκευση για plots
end


%% ΣΧΗΜΑΤΑ

figure('Name','Control inputs u_{i,j}(t) per agent & joint');
% --- Agent 1 ---
subplot(5,2,1);
plot(t, u_total(:,1), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{1,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(5,2,2);
plot(t, u_total(:,2), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{1,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 2 ---
subplot(5,2,3);
plot(t, u_total(:,3), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{2,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(5,2,4);
plot(t, u_total(:,4), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{2,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 3 ---
subplot(5,2,5);
plot(t, u_total(:,5), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{3,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(5,2,6);
plot(t, u_total(:,6), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{3,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 4 ---
subplot(5,2,7);
plot(t, u_total(:,7), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{4,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(5,2,8);
plot(t, u_total(:,8), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{4,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 5 ---
subplot(5,2,9);
plot(t, u_total(:,9), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{5,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');
xlabel('$t\,[\mathrm{s}]$','Interpreter','latex');

subplot(5,2,10);
plot(t, u_total(:,10), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{5,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');
xlabel('$t\,[\mathrm{s}]$','Interpreter','latex');

% es (full space)
figure('Name','Error es per joint and agent'); 
plot(t, es_totall(:,1), 'LineWidth',1.2); hold on;
plot(t, es_totall(:,2), 'LineWidth',1.2);
plot(t, es_totall(:,3), 'LineWidth',1.2);
plot(t, es_totall(:,4), 'LineWidth',1.2);
plot(t, es_totall(:,5), 'LineWidth',1.2);
plot(t, es_totall(:,6), 'LineWidth',1.2);
plot(t, es_totall(:,7), 'LineWidth',1.2);
plot(t, es_totall(:,8), 'LineWidth',1.2);
plot(t, es_totall(:,9), 'LineWidth',1.2);
plot(t, es_totall(:,10), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$e_{s,k}$','Interpreter','latex');
title('Error $e_s$ per joint and agent ','Interpreter','latex');
legend('$e_{s,1,1}$','$e_{s,1,2}$', ...
       '$e_{s,2,1}$','$e_{s,2,2}$', ...
       '$e_{s,3,1}$','$e_{s,3,2}$', ...
       '$e_{s,4,1}$','$e_{s,4,2}$', ...
       '$e_{s,5,1}$','$e_{s,5,2}$', ...
       'Interpreter','latex','Location','best');

figure('Name','Errors ex per joint and agent');
% ---------- ex ----------
plot(t, ex_total(:,1), 'LineWidth',1.2); hold on;
plot(t, ex_total(:,2), 'LineWidth',1.2);
plot(t, ex_total(:,3), 'LineWidth',1.2);
plot(t, ex_total(:,4), 'LineWidth',1.2);
plot(t, ex_total(:,5), 'LineWidth',1.2);
plot(t, ex_total(:,6), 'LineWidth',1.2);
plot(t, ex_total(:,7), 'LineWidth',1.2);
plot(t, ex_total(:,8), 'LineWidth',1.2);
plot(t, ex_total(:,9), 'LineWidth',1.2);
plot(t, ex_total(:,10), 'LineWidth',1.2);
grid on; grid minor; box on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$e_{x,k}$','Interpreter','latex');
title('Error $e_x$ per joint and agent ','Interpreter','latex');
legend('$e_{x,1,1}$','$e_{x,1,2}$', ...
       '$e_{x,2,1}$','$e_{x,2,2}$', ...
       '$e_{x,3,1}$','$e_{x,3,2}$', ...
       '$e_{x,4,1}$','$e_{x,4,2}$', ...
       '$e_{x,5,1}$','$e_{x,5,2}$', ...
       'Interpreter','latex','Location','best');

% ---------- ev ----------
figure('Name','Errors ev per joint and agent');
plot(t, ev_total(:,1), 'LineWidth',1.2); hold on;
plot(t, ev_total(:,2), 'LineWidth',1.2);
plot(t, ev_total(:,3), 'LineWidth',1.2);
plot(t, ev_total(:,4), 'LineWidth',1.2);
plot(t, ev_total(:,5), 'LineWidth',1.2);
plot(t, ev_total(:,6), 'LineWidth',1.2);
plot(t, ev_total(:,7), 'LineWidth',1.2);
plot(t, ev_total(:,8), 'LineWidth',1.2);
plot(t, ev_total(:,9), 'LineWidth',1.2);
plot(t, ev_total(:,10), 'LineWidth',1.2);
grid on; grid minor; box on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$e_{v,k}$','Interpreter','latex');
title('Error $e_v$ per joint and agent' ,'Interpreter','latex');
legend('$e_{v,1,1}$','$e_{v,1,2}$', ...
       '$e_{v,2,1}$','$e_{v,2,2}$', ...
       '$e_{v,3,1}$','$e_{v,3,2}$', ...
       '$e_{v,4,1}$','$e_{v,4,2}$', ...
       '$e_{v,5,1}$','$e_{v,5,2}$', ...
       'Interpreter','latex','Location','best');

% θέσεις q_{i,1} (joint 1)
figure('Name','Positions of each agent for joint 1');
plot(t, q(:,1), 'LineWidth',1.2); hold on;
plot(t, q(:,3), 'LineWidth',1.2);
plot(t, q(:,5), 'LineWidth',1.2);
plot(t, q(:,7), 'LineWidth',1.2);
plot(t, q(:,9), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$q_{i,1}$ [rad]','Interpreter','latex');
title('Joint 1 positions ($q_{i,1}$) of all agents','Interpreter','latex');
legend('agent 1 - $q_1$','agent 2 - $q_1$', ...
       'agent 3 - $q_1$','agent 4 - $q_1$', ...
       'agent 5 - $q_1$', ...
       'Location','best','Interpreter','latex');

% θέσεις q_{i,2} (joint 2)
figure('Name','Positions of each agent for joint 2');
plot(t, q(:,2), 'LineWidth',1.2); hold on;
plot(t, q(:,4), 'LineWidth',1.2);
plot(t, q(:,6), 'LineWidth',1.2);
plot(t, q(:,8), 'LineWidth',1.2);
plot(t, q(:,10), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$q_{i,2}$ [rad]','Interpreter','latex');
title('Joint 2 positions ($q_{i,2}$) of all agents','Interpreter','latex');
legend('agent 1 - $q_2$','agent 2 - $q_2$', ...
       'agent 3 - $q_2$','agent 4 - $q_2$', ...
       'agent 5 - $q_2$', ...
       'Location','best','Interpreter','latex');

% ταχύτητες \dot{q}_{i,1} (joint 1)
figure('Name','Velocities of each agent for joint 1');
plot(t, v(:,1), 'LineWidth',1.2); hold on;
plot(t, v(:,3), 'LineWidth',1.2);
plot(t, v(:,5), 'LineWidth',1.2);
plot(t, v(:,7), 'LineWidth',1.2);
plot(t, v(:,9), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{q}_{i,1}$ [rad/s]','Interpreter','latex');
title('Joint 1 velocities ($\dot{q}_{i,1}$) of all agents','Interpreter','latex');
legend('agent 1 - $\dot{q}_1$','agent 2 - $\dot{q}_1$', ...
       'agent 3 - $\dot{q}_1$','agent 4 - $\dot{q}_1$', ...
       'agent 5 - $\dot{q}_1$', ...
       'Location','best','Interpreter','latex');

% ταχύτητες \dot{q}_{i,2} (joint 2)
figure('Name','Velocities of each agent for joint 2');
plot(t, v(:,2), 'LineWidth',1.2); hold on;
plot(t, v(:,4), 'LineWidth',1.2);
plot(t, v(:,6), 'LineWidth',1.2);
plot(t, v(:,8), 'LineWidth',1.2);
plot(t, v(:,10), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{q}_{i,2}$ [rad/s]','Interpreter','latex');
title('Joint 2 velocities ($\dot{q}_{i,2}$) of all agents','Interpreter','latex');
legend('agent 1 - $\dot{q}_2$','agent 2 - $\dot{q}_2$', ...
       'agent 3 - $\dot{q}_2$','agent 4 - $\dot{q}_2$', ...
       'agent 5 - $\dot{q}_2$', ...
       'Location','best','Interpreter','latex');

% \rho_s(t) vs ||e_s||
figure('Name','\rho_s(t) vs e_s');
yyaxis left
p1 = plot(t, rs_profile, 'LineWidth', 2, 'Color', [0.70 0.85 1.00]);  
hold on; grid on;
ylabel('$\rho_s(t)$ , $e_s$','Interpreter','latex','Color','k');
axL = gca; axL.YColor = 'k'; axL.XColor = 'k';

yyaxis right
p2 = plot(t, es_norm_r, 'LineWidth', 1.6, 'Color', [0.494 0.227 0.949]);
ylabel('','Interpreter','latex','Color','k');
axR = gca; axR.YColor = 'k'; axR.XColor = 'k';

xlabel('$t$ [s]','Interpreter','latex','Color','k');
title('$\rho_s(t)$ and $e_s$ over time','Interpreter','latex');
legend([p1 p2], '$\rho_s(t)$', '$e_s$', 'Interpreter','latex','Location','best');
box on;

% \hat{v} (observer estimates) για joint 1
figure('Name','Estimated velocities \hat{v}_{i,1} (joint 1)');
plot(t, vhat(:,1), 'LineWidth',1.2); hold on;
plot(t, vhat(:,3), 'LineWidth',1.2);
plot(t, vhat(:,5), 'LineWidth',1.2);
plot(t, vhat(:,7), 'LineWidth',1.2);
plot(t, vhat(:,9), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\hat{v}_{i,1}$ [rad/s]','Interpreter','latex');
title('Observer joint 1 ($\hat{v}_{i,1}$)','Interpreter','latex');
legend('agent 1 - $\hat{v}_1$','agent 2 - $\hat{v}_1$', ...
       'agent 3 - $\hat{v}_1$','agent 4 - $\hat{v}_1$', ...
       'agent 5 - $\hat{v}_1$', ...
       'Location','best','Interpreter','latex');

% \hat{v} (observer estimates) για joint 2
figure('Name','Estimated velocities \hat{v}_{i,2} (joint 2)');
plot(t, vhat(:,2), 'LineWidth',1.2); hold on;
plot(t, vhat(:,4), 'LineWidth',1.2);
plot(t, vhat(:,6), 'LineWidth',1.2);
plot(t, vhat(:,8), 'LineWidth',1.2);
plot(t, vhat(:,10), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\hat{v}_{i,2}$ [rad/s]','Interpreter','latex');
title('Observer joint 2 ($\hat{v}_{i,2}$)','Interpreter','latex');
legend('agent 1 - $\hat{v}_2$','agent 2 - $\hat{v}_2$', ...
       'agent 3 - $\hat{v}_2$','agent 4 - $\hat{v}_2$', ...
       'agent 5 - $\hat{v}_2$', ...
       'Location','best','Interpreter','latex');

end


function dy = main(t,y,rv_inf,rv_0,tv,rs_inf,rs_0,ts,Proj)

% thesi , taxythta , ektimhsh twn 5 praktorwn
q    = y(1:10);
v    = y(11:20); 
vhat = y(21:30);  

Kv    = 2; 
gamma = 15;

% Κέρδος Ks στον μειωμένο χώρο (όπως στο κυρίως)
Ks_full_diag = [46 46 65 78 78 93 54 70 54 70];
Ks = Proj.KQ * diag(Ks_full_diag) * Proj.KQT;   % 8x8

% Προβολή στον μειωμένο χώρο
x_r    = projectVector(Proj, q);      
v_r    = projectVector(Proj, v);      
vhat_r = projectVector(Proj, vhat);   

n_full = length(q);            % = 10
n_red  = size(Proj.KQ,1);      % = 8

%  Rv 
if (t < tv)
    Rv_scalar = (2*(rv_0 - rv_inf)/(tv^3))*t^3 ...
                - 1.5*tv*(2*(rv_0 - rv_inf)/(tv^3))*t^2 + rv_0;
else
    Rv_scalar = rv_inf;
end
R1 = Rv_scalar * eye(n_full);           % 10x10
Rv = Proj.KQ * R1 * Proj.KQT;           % 8x8

% Rs 
if (t < ts)
    Rs_scalar = (2*(rs_0 - rs_inf)/(ts^3))*t^3 ...
                - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3))*t^2 + rs_0;
else
    Rs_scalar = rs_inf;
end
R2 = Rs_scalar * eye(n_full);           % 10x10
Rs = Proj.KQ * R2 * Proj.KQT;           % 8x8

% Σφάλματα στον μειωμένο χώρο
Lbar  = Proj.reducedLaplacian ;  
KronL = kron(Lbar, eye(2));
ex = KronL * x_r;
ev = KronL * vhat_r;  
es = v_r - vhat_r + gamma*ex;

xi1 = Rv \ ev;    % 8x1
xi2 = Rs \ es;    % 8x1

% r1,r2 & epsilons
epsilon1 = zeros(n_red,1);  
epsilon2 = zeros(n_red,1);  
r1       = zeros(n_red,n_red);
r2       = zeros(n_red,n_red);

for k = 1:n_red
    epsilon1(k) = log((1 + xi1(k))/(1 - xi1(k)));
    r1(k,k)     = 2 / ((1 - xi1(k)^2) * Rv(k,k));
    epsilon2(k) = log((1 + xi2(k))/(1 - xi2(k)));
    r2(k,k)     = 2 / ((1 - xi2(k)^2) * Rs(k,k));
end

u_r     = -Ks * r2 * epsilon2;   % 8x1
dvhat_r = -Kv * r1 * epsilon1;   % 8x1

% Προβολή πίσω στον πλήρη χωρο
u      = Proj.KQT * u_r;         % 10x1
dv_hat = Proj.KQT * dvhat_r;     % 10x1

% Διαταραχές (10×1) 
if t > 2 && t < 3
    d =  [2.5*sin(30*pi*t);  2.5*sin(40*pi*t);   % agent 1
          2*sin(40*pi*t);    2.5*cos(30*pi*t);   % agent 2
          2.5*cos(40*pi*t);  2*sin(20*pi*t);     % agent 3
          2*cos(30*pi*t);    2.5*sin(40*pi*t);   % agent 4
          2.5*sin(30*pi*t);  2.5*sin(40*pi*t)];  % agent 5 (παρόμοια με 1)
else
    d = zeros(10,1);
end

dy = zeros(30,1);  

dy(1:10) = v;

% ----------------------- Agent 1 -----------------------
Iz1=0.96; Iz2=0.81; m1=0.2; m2=0.1; l1=0.5; l2=0.4; g=9.81; k1=1; k2=1;
c1  = cos(y(1)); c12 = cos(y(1)+y(2)); s2  = sin(y(2)); c2  = cos(y(2)); %#ok<NASGU>
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(12) + k1,   -c*(y(11)+y(12));
          c*y(11),          k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(11:12) = M \ ( u(1:2) + d(1:2) - C1*[y(11); y(12)] - G1 );

% ----------------------- Agent 2 -----------------------
Iz1=0.6; Iz2=1.1; m1=0.12; m2=0.24; l1=0.3; l2=0.6; g=9.81; k1=0.6; k2=1.1;
c1  = cos(y(3)); c12 = cos(y(3)+y(4)); s2  = sin(y(4)); c2  = cos(y(4)); %#ok<NASGU>
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(14) + k1,   -c*(y(13)+y(14));
          c*y(13),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(13:14) = M \ ( u(3:4) + d(3:4) - C1*[y(13); y(14)] - G1 );

% ----------------------- Agent 3 -----------------------
Iz1=0.8; Iz2=0.6; m1=0.16; m2=0.12; l1=0.4; l2=0.3; g=9.81; k1=0.8; k2=0.6;
c1  = cos(y(5)); c12 = cos(y(5)+y(6)); s2  = sin(y(6)); c2  = cos(y(6)); %#ok<NASGU>
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(16) + k1,   -c*(y(15)+y(16));
          c*y(15),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(15:16) = M \ ( u(5:6) + d(5:6) - C1*[y(15); y(16)] - G1 );

% ----------------------- Agent 4 -----------------------
Iz1=1.1; Iz2=0.8; m1=0.24; m2=0.16; l1=0.6; l2=0.4; g=9.81; k1=1.1; k2=0.8;
c1  = cos(y(7)); c12 = cos(y(7)+y(8)); s2  = sin(y(8)); c2  = cos(y(8)); %#ok<NASGU>
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(18) + k1,   -c*(y(17)+y(18));
          c*y(17),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(17:18) = M \ ( u(7:8) + d(7:8) - C1*[y(17); y(18)] - G1 );

% ----------------------- Agent 5 -----------------------
% ίδιου τύπου δυναμική, μπορείς να αλλάξεις παραμέτρους αν θες ετερογένεια
Iz1=0.96; Iz2=0.81; m1=0.2; m2=0.1; l1=0.5; l2=0.4; g=9.81; k1=1; k2=1;
c1  = cos(y(9)); c12 = cos(y(9)+y(10)); s2  = sin(y(10)); c2  = cos(y(10)); %#ok<NASGU>
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*c2);
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*c2); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4; M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [ -c*y(20) + k1,   -c*(y(19)+y(20));
          c*y(19),         k2 ];
G1  = [ 0.5*m1*g*l1*c1 + m2*g*(l1*c1 + 0.5*l2*c12);
        0.5*m2*g*l2*c12 ];
dy(19:20) = M \ ( u(9:10) + d(9:10) - C1*[y(19); y(20)] - G1 );

% Observer derivative
dy(21:30) = dv_hat;

end
