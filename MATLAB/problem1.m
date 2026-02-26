function result = problem1()
%1o problhma
% Πίνακας γειτνίασης και Laplacian 
A = [0 1 0 1;
     1 0 1 0;
     0 1 0 1;
     1 0 1 0];

L = diag(sum(A,2)) - A;  

M = 2;   % αρθρώσεις ανά πράκτορα

% Παράμετροι observer/controller 
rv_inf = 1e-3; 
rv_0   = 3; 
tv     = 4.5;

rs_inf = 6*1e-4; 
rs_0   = 15;  %ΟΚ 
ts     = 6;

gamma = 5;  

tspan  = [0 10];

Proj = buildReducedLaplacian(L, 2); % reduced Laplacian (Lbar) & KQ,KQT

% Αρχικές (ΠΛΗΡΗΣ χώρος 8×1)
q0    = [11*pi/18; 21*pi/36; 5*pi/9; 4*pi/9; 5*pi/12; 13*pi/36; 19*pi/36; pi/2];
v0    = zeros(8,1);
%vhat0 = [-0.1; 0.3; -0.3; 0.2; 0.2; -0.1; 0.5; -0.3];
vhat0 = [-0.1; 0.2; -0.1; 0.2; 0.3; -0.1; -0.1; -0.3;];
%vhat0 = [ -0.16; 0.10; 0.07; -0.04; 0.11; -0.06; -0.01; 0.02 ];


% y0 στον πλήρη χώρο 
y0 = [q0; v0; vhat0];

options = odeset('RelTol',1e-9, 'AbsTol',1e-9);
[t,res] = ode15s(@(t,y) main(t,y,rv_inf,rv_0,tv,rs_inf,rs_0,ts,Proj), tspan, y0, options);

result = [t , res];

% Αποτελέσματα (πλήρης χώρος)
q       = res(:,1:8);        % θέσεις 8×1
v       = res(:,9:16);       % ταχύτητες 8×1
vhat    = res(:,17:24);      % εκτίμηση 8×1

% υπολογισμός σφαλμάτων & ελέγχου u(t) 
times      = length(t);

%Ks    = Proj.KQ * diag([10 10 10 10 10 10 10 10]) * Proj.KQT; 
%Ks = Proj.KQ * (80 * eye(8)) * Proj.KQT;
%Ks = Proj.KQ * diag([36 36 50 60 60 72 42 54]) * Proj.KQT;
%Ks = Proj.KQ * (40 * eye(8)) * Proj.KQT;
Ks = Proj.KQ * diag([46 46 65 78 78 93 54 70]) * Proj.KQT;
%Ks = Proj.KQ * diag([46.8 46.8 65 78 78 93.6 54.6 70.2]) * Proj.KQT;
%Ks = Proj.KQ * diag([36 36 50 60 60 72 42 54]) * Proj.KQT;

Kv = 2;                      % ίδιο με το main()

for i = 1:times

    yi   = res(i,:).';
    q_i  = yi(1:8);
    v_i  = yi(9:16);
    vh_i = yi(17:24);

    % Προβολές στον μειωμένο χώρο των αποτελεσμάτων της ODE
    x_r    = projectVector(Proj, q_i);
    v_r    = projectVector(Proj, v_i);
    vhat_r = projectVector(Proj, vh_i);

    %  Rs
    if t(i) < ts
        R22 = (2*(rs_0 - rs_inf)/(ts^3))*t(i)^3 - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3))*t(i)^2 + rs_0;
        R2  = diag([R22 R22 R22 R22 R22 R22 R22 R22]);   % πλήρης χώρος 8x8
        rs_profile(i) = R22;                              % ρs(t) (scalar)
    else
        R2  = diag([rs_inf rs_inf rs_inf rs_inf rs_inf rs_inf rs_inf rs_inf]);
        rs_profile(i) = rs_inf;
    end
    Rs = Proj.KQ * R2 * Proj.KQT;     % 6x6

    % Σφάλματα στον μειωμένο χώρο
    Lbar  = Proj.reducedLaplacian;
    KronL = kron(Lbar, eye(2));
    ex_r  = KronL * x_r;
    ev_r  = KronL * vhat_r;           % όπως στη main
    es_r  = v_r - vhat_r + gamma*ex_r;

    % Προβολή σφαλμάτων στον πλήρη χώρο
    ex2 = Proj.KQT * ex_r;            % 8x1
    ev2 = Proj.KQT * ev_r;            % 8x1
    es2 = Proj.KQT * es_r;            % 8x1

    % Αποθήκευση για plots
    es_totall(i,:) = es2.';       
    ex_total(i,:)  = ex2.';
    ev_total(i,:)  = ev2.';

    es_norm_r(i) = norm(es2, 2);      

    % Υπολογισμός u(t) 
    xi2 = Rs \ es_r;

    epsilon2 = zeros(6,1);
    r2       = zeros(6,6);
    for j = 1:6
        epsilon2(j) = log((1 + xi2(j)) / (1 - xi2(j)));
        r2(j,j)     = 2 / ((1 - xi2(j)^2) * Rs(j,j));
    end
    
    u_r = -Ks * r2 * epsilon2;   % 6x1
    u   = Proj.KQT * u_r;        % 8x1 (πλήρης χώρος)
    u_total(i,:) = u.';

    
    % Rv (στον ίδιο χρονισμό με main)
    if t(i) < tv
        Rv_scalar = (2*(rv_0 - rv_inf)/(tv^3))*t(i)^3 - 1.5*tv*(2*(rv_0 - rv_inf)/(tv^3))*t(i)^2 + rv_0;
    else
        Rv_scalar = rv_inf;
    end
    R1 = diag([Rv_scalar Rv_scalar Rv_scalar Rv_scalar Rv_scalar Rv_scalar Rv_scalar Rv_scalar]);
    Rv = Proj.KQ * R1 * Proj.KQT;   % 6x6

    xi1 = Rv \ ev_r;
    epsilon1 = zeros(6,1);
    r1 = zeros(6,6);
    for j = 1:6
        epsilon1(j) = log((1 + xi1(j))/(1 - xi1(j)));
        r1(j,j)     = 2 / ((1 - xi1(j)^2) * Rv(j,j));
    end

    dvhat_r = -Kv * r1 * epsilon1;      % 6x1
    dv_hat  = Proj.KQT * dvhat_r;       % 8x1 στον πλήρη χώρο
    dv_hat_total(i,:) = dv_hat.';       % αποθήκευση για plots
end


figure('Name','Control inputs u_{i,j}(t) per agent & joint');
% --- Agent 1 ---
subplot(4,2,1);
plot(t, u_total(:,1), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{1,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(4,2,2);
plot(t, u_total(:,2), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{1,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 2 ---
subplot(4,2,3);
plot(t, u_total(:,3), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{2,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(4,2,4);
plot(t, u_total(:,4), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{2,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 3 ---
subplot(4,2,5);
plot(t, u_total(:,5), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{3,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

subplot(4,2,6);
plot(t, u_total(:,6), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{3,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');

% --- Agent 4 ---
subplot(4,2,7);
plot(t, u_total(:,7), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{4,1}\,[\mathrm{N\cdot m}]$','Interpreter','latex');
xlabel('$t\,[\mathrm{s}]$','Interpreter','latex');

subplot(4,2,8);
plot(t, u_total(:,8), 'LineWidth', 2); grid on;
set(gca,'FontSize',10);
ylabel('$u_{4,2}\,[\mathrm{N\cdot m}]$','Interpreter','latex');
xlabel('$t\,[\mathrm{s}]$','Interpreter','latex');

% es (full space)
figure('Name','Error es per joint and agent:'); 
plot(t, es_totall(:,1), 'LineWidth',1.2); hold on;
plot(t, es_totall(:,2), 'LineWidth',1.2);
plot(t, es_totall(:,3), 'LineWidth',1.2);
plot(t, es_totall(:,4), 'LineWidth',1.2);
plot(t, es_totall(:,5), 'LineWidth',1.2);
plot(t, es_totall(:,6), 'LineWidth',1.2);
plot(t, es_totall(:,7), 'LineWidth',1.2);
plot(t, es_totall(:,8), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$e_{s,k}$','Interpreter','latex');
title('Error $es$ per joint and agent ','Interpreter','latex');
legend('$e_{s,1,1}$','$e_{s,1,2}$','$e_{s,2,1}$','$e_{s,2,2}$', ...
       '$e_{s,3,1}$','$e_{s,3,2}$','$e_{s,4,1}$','$e_{s,4,2}$', ...
       'Interpreter','latex','Location','best','Interpreter','latex');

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
grid on; grid minor; box on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$e_{x,k}$','Interpreter','latex');
title('Error $ex$ per joint and agent ','Interpreter','latex');
legend('$e_{x,1,1}$','$e_{x,1,2}$','$e_{x,2,1}$','$e_{x,2,2}$', ...
       '$e_{x,3,1}$','$e_{x,3,2}$','$e_{x,4,1}$','$e_{x,4,2}$', ...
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
grid on; grid minor; box on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$e_{v,k}$','Interpreter','latex');
title('Error $ev$ per joint and agent' ,'Interpreter','latex');
legend('$e_{v,1,1}$','$e_{v,1,2}$','$e_{v,2,1}$','$e_{v,2,2}$', ...
       '$e_{v,3,1}$','$e_{v,3,2}$','$e_{v,4,1}$','$e_{v,4,2}$', ...
       'Interpreter','latex','Location','best');

% theseis q_{i,1} gia link 1
figure('Name','Positions of each agent for joint 1:');
plot(t, q(:,1), 'LineWidth',1.2); hold on;
plot(t, q(:,3), 'LineWidth',1.2);
plot(t, q(:,5), 'LineWidth',1.2);
plot(t, q(:,7), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$q_{i,1}$ [rad]','Interpreter','latex');
title('Joint 1 positions ($q_{i,1}$) of all agents','Interpreter','latex');
legend('agent 1 - $q_1$','agent 2 - $q_1$','agent 3 - $q_1$','agent 4 - $q_1$', ...
       'Location','best','Interpreter','latex');

% theseis q_{i,2} gia link 2
figure('Name','Positions of each agent for joint 2:');
plot(t, q(:,2), 'LineWidth',1.2); hold on;
plot(t, q(:,4), 'LineWidth',1.2);
plot(t, q(:,6), 'LineWidth',1.2);
plot(t, q(:,8), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$q_{i,2}$ [rad]','Interpreter','latex');
title('Joint 2 positions ($q_{i,2}$) of all agents','Interpreter','latex');
legend('agent 1 - $q_2$','agent 2 - $q_2$','agent 3 - $q_2$','agent 4 - $q_2$', ...
       'Location','best','Interpreter','latex');

% ταχυτητες \dot{q}_{i,1} για λινκ 1
figure('Name','Velocities of each agent for joint 1:');
plot(t, v(:,1), 'LineWidth',1.2); hold on;
plot(t, v(:,3), 'LineWidth',1.2);
plot(t, v(:,5), 'LineWidth',1.2);
plot(t, v(:,7), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{q}_{i,1}$ [rad/s]','Interpreter','latex');
title('Joint 1 velocities ($\dot{q}_{i,1}$) of all agents','Interpreter','latex');
legend('agent 1 - $\dot{q}_1$','agent 2 - $\dot{q}_1$','agent 3 - $\dot{q}_1$','agent 4 - $\dot{q}_1$', ...
       'Location','best','Interpreter','latex');

% ταχυτητες \dot{q}_{i,2} gia link 2
figure('Name','Velocities of each agent for joint 2:');
plot(t, v(:,2), 'LineWidth',1.2); hold on;
plot(t, v(:,4), 'LineWidth',1.2);
plot(t, v(:,6), 'LineWidth',1.2);
plot(t, v(:,8), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{q}_{i,2}$ [rad/s]','Interpreter','latex');
title('Joint 2 velocities ($\dot{q}_{i,2}$) of all agents','Interpreter','latex');
legend('agent 1 - $\dot{q}_2$','agent 2 - $\dot{q}_2$','agent 3 - $\dot{q}_2$','agent 4 - $\dot{q}_2$', ...
       'Location','best','Interpreter','latex');

 %{
figure('Name','Observer derivative d\hat{v}_{i,1} (joint 1)');
plot(t, dv_hat_total(:,1), 'LineWidth',1.2); hold on;
plot(t, dv_hat_total(:,3), 'LineWidth',1.2);
plot(t, dv_hat_total(:,5), 'LineWidth',1.2);
plot(t, dv_hat_total(:,7), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{\hat{v}}_{i,1}$ [rad/s$^2$]','Interpreter','latex');
title('Observer joint 1 ($\dot{\hat{v}}_{i,1}$)','Interpreter','latex');
legend('agent 1','agent 2','agent 3','agent 4','Location','best','Interpreter','latex');

figure('Name','Observer derivative d\hat{v}_{i,2} (joint 2)');
plot(t, dv_hat_total(:,2), 'LineWidth',1.2); hold on;
plot(t, dv_hat_total(:,4), 'LineWidth',1.2);
plot(t, dv_hat_total(:,6), 'LineWidth',1.2);
plot(t, dv_hat_total(:,8), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{\hat{v}}_{i,2}$ [rad/s$^2$]','Interpreter','latex');
title('Observer joint 2 ($\dot{\hat{v}}_{i,2}$)','Interpreter','latex');
legend('agent 1','agent 2','agent 3','agent 4','Location','best','Interpreter','latex');



 %}

figure('Name','\rho_s(t) vs e_s');
yyaxis left
p1 = plot(t, rs_profile, 'LineWidth', 2, 'Color', [0.70 0.85 1.00]);  % navy
hold on; grid on;
ylabel('$\rho_s(t)$ , $es$','Interpreter','latex','Color','k');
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
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\hat{v}_{i,1}$ [rad/s]','Interpreter','latex');
title('Observer joint 1 ($\hat{v}_{i,1}$)','Interpreter','latex');
legend('agent 1 - $\hat{v}_1$','agent 2 - $\hat{v}_1$', ...
       'agent 3 - $\hat{v}_1$','agent 4 - $\hat{v}_1$', ...
       'Location','best','Interpreter','latex');

% \hat{v} (observer estimates) για joint 2
figure('Name','Estimated velocities \hat{v}_{i,2} (joint 2)');
plot(t, vhat(:,2), 'LineWidth',1.2); hold on;
plot(t, vhat(:,4), 'LineWidth',1.2);
plot(t, vhat(:,6), 'LineWidth',1.2);
plot(t, vhat(:,8), 'LineWidth',1.2);
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\hat{v}_{i,2}$ [rad/s]','Interpreter','latex');
title('Observer joint 2 ($\hat{v}_{i,2}$)','Interpreter','latex');
legend('agent 1 - $\hat{v}_2$','agent 2 - $\hat{v}_2$', ...
       'agent 3 - $\hat{v}_2$','agent 4 - $\hat{v}_2$', ...
       'Location','best','Interpreter','latex');


end


function dy = main(t,y,rv_inf,rv_0,tv,rs_inf,rs_0,ts,Proj)

% thesi , taxythta , ektimhsh twn 4wn praktorw
q    = y(1:8);
v    = y(9:16); 
vhat = y(17:24);  

Kv    = 2; 
gamma = 5;

%Κέρδος Ks στον μειωμένο χώρο
%Ks = Proj.KQ * (25 * eye(8)) * Proj.KQT;
%Ks = Proj.KQ * diag([36 36 50 60 60 72 42 54]) * Proj.KQT;
%Ks = Proj.KQ * (80 * eye(8)) * Proj.KQT;
%Ks = Proj.KQ * diag([66 66 80 90 90 102 72 84]) * Proj.KQT;
%Ks = Proj.KQ * diag([46.8 46.8 65 78 78 93.6 54.6 70.2]) * Proj.KQT;
%Ks = Proj.KQ * (40 * eye(8)) * Proj.KQT;
Ks = Proj.KQ * diag([46 46 65 78 78 93 54 70]) * Proj.KQT;

% Προβολή στον μειωμενο χωρο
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
Lbar  = Proj.reducedLaplacian ;  
KronL = kron(Lbar, eye(2));
ex = KronL * x_r;
ev = KronL * vhat_r;  
es = v_r - vhat_r + gamma*ex;

xi1 = Rv \ ev;
xi2 = Rs \ es;

% r1,r2 & epsilons
epsilon1 = zeros(6,1);  
epsilon2 = zeros(6,1);  

for i = 1:6
    epsilon1(i) = log((1 + xi1(i))/(1 - xi1(i)));
    r1(i,i)     = 2 / ((1 - xi1(i)^2) * Rv(i,i));
    epsilon2(i) = log((1 + xi2(i))/(1 - xi2(i)));
    r2(i,i)     = 2 / ((1 - xi2(i)^2) * Rs(i,i));
end

u_r     = -Ks * r2 * epsilon2;   % 6x1
dvhat_r = -Kv * r1 * epsilon1;   % 6x1
dv_hat     = Proj.KQT * dvhat_r;


% Προβολή πίσω στον πλήρη χωρο
u  = Proj.KQT * u_r;       

% Διαταραχές (8×1) 
%d = [10*sin(30*pi*t);  5*sin(40*pi*t);
 %    10*sin(40*pi*t); 15*cos(30*pi*t);
  %    5*cos(40*pi*t); 15*sin(20*pi*t);
   %  20*cos(30*pi*t);  5*sin(40*pi*t)];


%d = zeros(8,1);  


if t > 2 && t < 3
d =  [2.5*sin(30*pi*t);  2.5*sin(40*pi*t);
     2*sin(40*pi*t); 2.5*cos(30*pi*t);
      2.5*cos(40*pi*t); 2*sin(20*pi*t);
     2*cos(30*pi*t);  2.5*sin(40*pi*t)];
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

            
dv_hat = Proj.KQT * dvhat_r;
dy(17:24) = dv_hat;

end
