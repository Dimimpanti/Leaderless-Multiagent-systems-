function result = problem2()

A = [0 1 0 0;   % κόμβος 1 λαμβάνει από 2
     0 0 0 0;   % κόμβος 2 δεν λαμβάνει
     0 1 0 0;   % κόμβος 3 λαμβάνει από 2
     1 0 1 0];  % κόμβος 4 λαμβάνει από 1 και 3

L = diag(sum(A,2)) - A;
N = 4;     % πλήθος πρακτόρων

M = 2;     % αρθρώσεις ανά πράκτορα  

rs_inf = 6*1e-4; 
rs_0 = 7; 
ts     = 9;

gamma = 10;

mu1 = 5;   % για S 
mu2 = 2;   % για η 

tspan = [0 10];  

% --- Αρχικές συνθήκες ---
q0 = [11*pi/18; 21*pi/36; 5*pi/9; 4*pi/9; 5*pi/12; 13*pi/36; 19*pi/36; pi/2];
v0 = zeros(8,1);
eta0 = [2;2;1.5; 1.5; 1.5;1;2;1.5];
%eta0 = q0;        
%  Αρχικοποίηση S(0) πίνακα 2x2 ανά πράκτορα
%  S_i(0) = [0  s_i
%            -s_i 0]
S1 = [0   0.2;  -0.2   0];
S2 = [0   0.3;  -0.3   0];
S3 = [0   0.1;  -0.1   0];
S4 = [0   0.5;  -0.5   0];
S0 = [S1(:); S2(:); S3(:); S4(:)];


% Ολική αρχική κατάσταση: [q ; v ; eta ; vec(S)]
y0 = [q0; v0; eta0; S0];

options = odeset('RelTol',1e-9, 'AbsTol',1e-9);
[t,res] = ode15s(@(t,y) main(t,y,rs_inf,rs_0,ts,L,mu1,mu2,gamma), tspan, y0, options);
result = [t, res];

%metablhtes katastashs
q    = res(:,1:8);
v    = res(:,9:16);
eta  = res(:,17:24);
Sall = res(:,25:40);   % κάθε γραμμή: vec([S1;S2;S3;S4])  μέγεθος 1x16



Nt = length(t);
N  = 4;          % πλήθος πρακτόρων
S12 = zeros(Nt,N);
S21 = zeros(Nt,N);

for k = 1:Nt
    S_vec_k = Sall(k,:).';   % 16x1
    for i = 1:N
        idx = (i-1)*4 + (1:4);        % τα 4 στοιχεία του S_i
        S_i = reshape(S_vec_k(idx),2,2);
        S12(k,i) = S_i(1,2);
        S21(k,i) = S_i(2,1);         % = -S12, αν ξεκινάς με [0 s; -s 0]
    end
end

% 1) Όπως στο σχήμα: S_i(1,2) για κάθε πράκτορα
figure('Name','Observer: S_i');
plot(t, S12(:,1), 'LineWidth',1.5); hold on;
plot(t, S12(:,2), 'LineWidth',1.5);
plot(t, S12(:,3), 'LineWidth',1.5);
plot(t, S12(:,4), 'LineWidth',1.5);
grid on;
xlabel('Time (seconds)','Interpreter','latex');
ylabel('$S_i$','Interpreter','latex');
legend('$S_1$','$S_2$','$S_3$','$S_4$', ...
       'Interpreter','latex','Location','best');
title('Evolution of $S_i$','Interpreter','latex');


% \hat v = S * eta  (σε κάθε χρονική στιγμή, πλήρης 8D)
vhat = zeros(length(t),8);
for k = 1:length(t)
    eta_k   = eta(k,:).';
    S_vec_k = Sall(k,:).';      % 4N x 1
    vhat_k  = zeros(8,1);
    for i = 1:N
        idx   = (i-1)*4 + (1:4);
        S_i   = reshape(S_vec_k(idx), 2, 2);  % πλήρες S_i
        eta_i = eta_k(2*i-1:2*i);
        vhat_k(2*i-1:2*i) = S_i * eta_i;
    end
    vhat(k,:) = vhat_k.';
end

% Κέρδη στον πλήρη χώρο (8x8)
Ks = diag([46 46 65 78 78 93 54 70]);

u_total   = zeros(length(t),8);
es_totall = zeros(length(t),8);

for k = 1:length(t)
    q_k    = q(k,:).';
    v_k    = v(k,:).';
    eta_k  = eta(k,:).';
    vhat_k = vhat(k,:).';

    %  Σφάλμα es
    es = (v_k - vhat_k) + gamma*(q_k - eta_k);   % 8x1

    %  Rs στον πλήρη χώρο 
    if t(k) < ts
        Rsc = (2*(rs_0 - rs_inf)/(ts^3))*t(k)^3 - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3))*t(k)^2 + rs_0;
    else
        Rsc = rs_inf;
    end
    Rs = diag(Rsc * ones(8,1));  

    %  PPC: xi2, epsilon2, r2 
    xi2       = Rs \ es;
    epsilon2  = log((1 + xi2) ./ (1 - xi2));
    r2        = diag( 2 ./ ((1 - xi2.^2) .* diag(Rs)) );

    %  controller
    u = -Ks * r2 * epsilon2;

    % Αποθήκευση για διαγράμματα
    u_total(k,:)   = u.';
    es_totall(k,:) = es.';  
end

% Έλεγχος u
figure('Name','Control inputs u_{i,j}(t) per agent & joint');
subplot(4,2,1); plot(t, u_total(:,1), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{1,1}$','Interpreter','latex');
subplot(4,2,2); plot(t, u_total(:,2), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{1,2}$','Interpreter','latex');
subplot(4,2,3); plot(t, u_total(:,3), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{2,1}$','Interpreter','latex');
subplot(4,2,4); plot(t, u_total(:,4), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{2,2}$','Interpreter','latex');
subplot(4,2,5); plot(t, u_total(:,5), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{3,1}$','Interpreter','latex');
subplot(4,2,6); plot(t, u_total(:,6), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{3,2}$','Interpreter','latex');
subplot(4,2,7); plot(t, u_total(:,7), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{4,1}$','Interpreter','latex'); xlabel('$t$','Interpreter','latex');
subplot(4,2,8); plot(t, u_total(:,8), 'LineWidth',2); grid on; set(gca,'FontSize',10); ylabel('$u_{4,2}$','Interpreter','latex'); xlabel('$t$','Interpreter','latex');

% Σφάλμα es
figure('Name','Error es per joint and agent');
plot(t, es_totall(:,1), 'LineWidth',1.2); hold on;
plot(t, es_totall(:,2), 'LineWidth',1.2);
plot(t, es_totall(:,3), 'LineWidth',1.2);
plot(t, es_totall(:,4), 'LineWidth',1.2);
plot(t, es_totall(:,5), 'LineWidth',1.2);
plot(t, es_totall(:,6), 'LineWidth',1.2);
plot(t, es_totall(:,7), 'LineWidth',1.2);
plot(t, es_totall(:,8), 'LineWidth',1.2);
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$e_{s,k}$','Interpreter','latex');
title('Error $e_s$ per joint and agent','Interpreter','latex');
legend('$e_{1,1}$','$e_{1,2}$','$e_{2,1}$','$e_{2,2}$', ...
       '$e_{3,1}$','$e_{3,2}$','$e_{4,1}$','$e_{4,2}$', ...
       'Interpreter','latex','Location','best');

% Θέσεις
figure('Name','Positions of each agent for joint 1');
plot(t, q(:,1), 'LineWidth',1.2); hold on;
plot(t, q(:,3), 'LineWidth',1.2);
plot(t, q(:,5), 'LineWidth',1.2);
plot(t, q(:,7), 'LineWidth',1.2);
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$q_{i,1}$ [rad]','Interpreter','latex');
title('Joint 1 positions ($q_{i,1}$)','Interpreter','latex');
legend('agent 1','agent 2','agent 3','agent 4','Location','best','Interpreter','latex');

figure('Name','Positions of each agent for joint 2');
plot(t, q(:,2), 'LineWidth',1.2); hold on;
plot(t, q(:,4), 'LineWidth',1.2);
plot(t, q(:,6), 'LineWidth',1.2);
plot(t, q(:,8), 'LineWidth',1.2);
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$q_{i,2}$ [rad]','Interpreter','latex');
title('Joint 2 positions ($q_{i,2}$)','Interpreter','latex');
legend('agent 1','agent 2','agent 3','agent 4','Location','best','Interpreter','latex');

% Ταχύτητες
figure('Name','Velocities of each agent for joint 1');
plot(t, v(:,1), 'LineWidth',1.2); hold on;
plot(t, v(:,3), 'LineWidth',1.2);
plot(t, v(:,5), 'LineWidth',1.2);
plot(t, v(:,7), 'LineWidth',1.2);
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$\dot{q}_{i,1}$ [rad/s]','Interpreter','latex');
title('Joint 1 velocities','Interpreter','latex');
legend('agent 1','agent 2','agent 3','agent 4','Location','best','Interpreter','latex');

figure('Name','Velocities of each agent for joint 2');
plot(t, v(:,2), 'LineWidth',1.2); hold on;
plot(t, v(:,4), 'LineWidth',1.2);
plot(t, v(:,6), 'LineWidth',1.2);
plot(t, v(:,8), 'LineWidth',1.2);
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$\dot{q}_{i,2}$ [rad/s]','Interpreter','latex');
title('Joint 2 velocities','Interpreter','latex');
legend('agent 1','agent 2','agent 3','agent 4','Location','best','Interpreter','latex');

% q vs η 
figure('Name','q vs \eta — joint 1');
hold on;
plot(t, q(:,1),  'LineWidth',1.4, 'DisplayName','agent 1 - $q_{1}$');
plot(t, eta(:,1),'--','LineWidth',1.4, 'DisplayName','agent 1 - $\eta_{1}$');
plot(t, q(:,3),  'LineWidth',1.4, 'DisplayName','agent 2 - $q_{1}$');
plot(t, eta(:,3),'--','LineWidth',1.4, 'DisplayName','agent 2 - $\eta_{1}$');
plot(t, q(:,5),  'LineWidth',1.4, 'DisplayName','agent 3 - $q_{1}$');
plot(t, eta(:,5),'--','LineWidth',1.4, 'DisplayName','agent 3 - $\eta_{1}$');
plot(t, q(:,7),  'LineWidth',1.4, 'DisplayName','agent 4 - $q_{1}$');
plot(t, eta(:,7),'--','LineWidth',1.4, 'DisplayName','agent 4 - $\eta_{1}$');
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$q_{i,1},\,\eta_{i,1}$','Interpreter','latex');
title('Joint 1: $q$ vs $\eta$','Interpreter','latex'); legend('show','Interpreter','latex','Location','best'); hold off;

figure('Name','q vs \eta — joint 2');
hold on;
plot(t, q(:,2),  'LineWidth',1.4, 'DisplayName','agent 1 - $q_{2}$');
plot(t, eta(:,2),'--','LineWidth',1.4, 'DisplayName','agent 1 - $\eta_{2}$');
plot(t, q(:,4),  'LineWidth',1.4, 'DisplayName','agent 2 - $q_{2}$');
plot(t, eta(:,4),'--','LineWidth',1.4, 'DisplayName','agent 2 - $\eta_{2}$');
plot(t, q(:,6),  'LineWidth',1.4, 'DisplayName','agent 3 - $q_{2}$');
plot(t, eta(:,6),'--','LineWidth',1.4, 'DisplayName','agent 3 - $\eta_{2}$');
plot(t, q(:,8),  'LineWidth',1.4, 'DisplayName','agent 4 - $q_{2}$');
plot(t, eta(:,8),'--','LineWidth',1.4, 'DisplayName','agent 4 - $\eta_{2}$');
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$q_{i,2},\,\eta_{i,2}$','Interpreter','latex');
title('Joint 2: $q$ vs $\eta$','Interpreter','latex'); legend('show','Interpreter','latex','Location','best'); hold off;

% dq vs S\eta
figure('Name','\dot{q} vs S\eta — joint 1');
hold on;
plot(t, v(:,1),     'LineWidth',1.4, 'DisplayName','agent 1 - $\dot q_{1}$');
plot(t, vhat(:,1),'--','LineWidth',1.4, 'DisplayName','agent 1 - $(S\eta)_{1}$');
plot(t, v(:,3),     'LineWidth',1.4, 'DisplayName','agent 2 - $\dot q_{1}$');
plot(t, vhat(:,3),'--','LineWidth',1.4, 'DisplayName','agent 2 - $(S\eta)_{1}$');
plot(t, v(:,5),     'LineWidth',1.4, 'DisplayName','agent 3 - $\dot q_{1}$');
plot(t, vhat(:,5),'--','LineWidth',1.4, 'DisplayName','agent 3 - $(S\eta)_{1}$');
plot(t, v(:,7),     'LineWidth',1.4, 'DisplayName','agent 4 - $\dot q_{1}$');
plot(t, vhat(:,7),'--','LineWidth',1.4, 'DisplayName','agent 4 - $(S\eta)_{1}$');
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$\dot q_{i,1},\, (S\eta)_{i,1}$','Interpreter','latex');
title('Joint 1: $\dot q$ vs $S\eta$','Interpreter','latex'); legend('show','Interpreter','latex','Location','best'); hold off;

figure('Name','\dot{q} vs S\eta — joint 2');
hold on;
plot(t, v(:,2),     'LineWidth',1.4, 'DisplayName','agent 1 - $\dot q_{2}$');
plot(t, vhat(:,2),'--','LineWidth',1.4, 'DisplayName','agent 1 - $(S\eta)_{2}$');
plot(t, v(:,4),     'LineWidth',1.4, 'DisplayName','agent 2 - $\dot q_{2}$');
plot(t, vhat(:,4),'--','LineWidth',1.4, 'DisplayName','agent 2 - $(S\eta)_{2}$');
plot(t, v(:,6),     'LineWidth',1.4, 'DisplayName','agent 3 - $\dot q_{2}$');
plot(t, vhat(:,6),'--','LineWidth',1.4, 'DisplayName','agent 3 - $(S\eta)_{2}$');
plot(t, v(:,8),     'LineWidth',1.4, 'DisplayName','agent 4 - $\dot q_{2}$');
plot(t, vhat(:,8),'--','LineWidth',1.4, 'DisplayName','agent 4 - $(S\eta)_{2}$');
grid on; xlabel('$t$ [s]','Interpreter','latex'); ylabel('$\dot q_{i,2},\, (S\eta)_{i,2}$','Interpreter','latex');
title('Joint 2: $\dot q$ vs $S\eta$','Interpreter','latex'); legend('show','Interpreter','latex','Location','best'); hold off;


% ---- 4-subplot figure: Positions & Velocities per joint (titles EXACTLY as provided) ----
figure('Name','Positions & Velocities per joint');
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

% (1) Joint 1 positions
nexttile; hold on;
plot(t, q(:,1), 'LineWidth',1.4, 'DisplayName','agent 1');
plot(t, q(:,3), 'LineWidth',1.4, 'DisplayName','agent 2');
plot(t, q(:,5), 'LineWidth',1.4, 'DisplayName','agent 3');
plot(t, q(:,7), 'LineWidth',1.4, 'DisplayName','agent 4');
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$q_{i,1}$ [rad]','Interpreter','latex');
title('Joint 1 positions ($q_{i,1}$)','Interpreter','latex');
legend('Interpreter','latex','Location','best'); hold off;

% (2) Joint 2 positions
nexttile; hold on;
plot(t, q(:,2), 'LineWidth',1.4, 'DisplayName','agent 1');
plot(t, q(:,4), 'LineWidth',1.4, 'DisplayName','agent 2');
plot(t, q(:,6), 'LineWidth',1.4, 'DisplayName','agent 3');
plot(t, q(:,8), 'LineWidth',1.4, 'DisplayName','agent 4');
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$q_{i,2}$ [rad]','Interpreter','latex');
title('Joint 2 positions ($q_{i,2}$)','Interpreter','latex');
legend('Interpreter','latex','Location','best'); hold off;

% (3) Joint 1 velocities
nexttile; hold on;
plot(t, v(:,1), 'LineWidth',1.4, 'DisplayName','agent 1');
plot(t, v(:,3), 'LineWidth',1.4, 'DisplayName','agent 2');
plot(t, v(:,5), 'LineWidth',1.4, 'DisplayName','agent 3');
plot(t, v(:,7), 'LineWidth',1.4, 'DisplayName','agent 4');
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{q}_{i,1}$ [rad/s]','Interpreter','latex');
title('Joint 1 velocities','Interpreter','latex');
legend('Interpreter','latex','Location','best'); hold off;

% (4) Joint 2 velocities
nexttile; hold on;
plot(t, v(:,2), 'LineWidth',1.4, 'DisplayName','agent 1');
plot(t, v(:,4), 'LineWidth',1.4, 'DisplayName','agent 2');
plot(t, v(:,6), 'LineWidth',1.4, 'DisplayName','agent 3');
plot(t, v(:,8), 'LineWidth',1.4, 'DisplayName','agent 4');
grid on;
xlabel('$t$ [s]','Interpreter','latex');
ylabel('$\dot{q}_{i,2}$ [rad/s]','Interpreter','latex');
title('Joint 2 velocities','Interpreter','latex');
legend('Interpreter','latex','Location','best'); hold off;

% --- Profile ρ_s(t) και νόρμα e_s(t) ---
% Αν δεν έχει ήδη υπολογιστεί:
rs_profile = rs_inf*ones(size(t));
idx = t < ts;
rs_profile(idx) = (2*(rs_0 - rs_inf)/(ts^3)).*t(idx).^3 ...
                - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3)).*t(idx).^2 ...
                + rs_0;

% Νόρμα e_s(t) (2-norm ανά χρονική στιγμή)
es_norm_2 = vecnorm(es_totall, 2, 2);

% --- Διπλός άξονας: ρ_s(t) vs ||e_s(t)||_2 ---
figure('Name','\rho_s(t) and e_s over time');
yyaxis left
p1 = plot(t, rs_profile, 'LineWidth', 2, 'Color', [0.70 0.85 1.00]); hold on; grid on;
ylabel('$\rho_s(t)$','Interpreter','latex','Color','k');
axL = gca; axL.YColor = 'k'; axL.XColor = 'k';

yyaxis right
p2 = plot(t, es_norm_2, 'LineWidth', 1.6, 'Color', [0.494 0.227 0.949]);
ylabel('','Interpreter','latex','Color','k');
axR = gca; axR.YColor = 'k'; axR.XColor = 'k';

xlabel('$t$ [s]','Interpreter','latex','Color','k');
title('$\rho_s(t)$ and $e_s$ over time','Interpreter','latex');
legend([p1 p2], '$\rho_s(t)$', '$e_s$', ...
       'Interpreter','latex','Location','best');
box on;


end  


function dy = main(t,y,rs_inf,rs_0,ts,L,mu1,mu2,gamma)

% Καταστάσεις πλήρης χώρος
q        = y(1:8);
v        = y(9:16);
eta      = y(17:24);
S_total  = y(25:40);   % vector όλων των S_i (4N x 1)

N = 4;

% Κέρδos conroller
Ks = diag([46 46 65 78 78 93 54 70]);

% \hat v = S * eta  
vhat = zeros(8,1);
for i = 1:N
    idx   = (i-1)*4 + (1:4);
    S_i   = reshape(S_total(idx), 2, 2);   
    eta_i = eta(2*i-1:2*i);
    vhat(2*i-1:2*i) = S_i * eta_i;
end


es = (v - vhat) + gamma*(q - eta);   % 8x1

% Rs 
if t < ts
    Rsc = (2*(rs_0 - rs_inf)/(ts^3))*t^3 - 1.5*ts*(2*(rs_0 - rs_inf)/(ts^3))*t^2 + rs_0;
else
    Rsc = rs_inf;
end
Rs = diag(Rsc * ones(8,1));   
xi2      = Rs \ es;                                  % 8x1
epsilon2 = log((1 + xi2) ./ (1 - xi2));              % 8x1
r2       = diag( 2 ./ ((1 - xi2.^2) .* diag(Rs)) );  % 8x8 διαγώνιος

% Controller
u = -Ks * r2 * epsilon2;

% Διαταραχές 
if t > 2 && t < 3
    base = [2.5*sin(30*pi*t);  2.5*sin(40*pi*t);
            2*sin(40*pi*t);    2.5*cos(30*pi*t);
            2.5*cos(40*pi*t);  2*sin(20*pi*t);
            2*cos(30*pi*t);    2.5*sin(40*pi*t)];
    d = 0.2 * base;   % 5 φορές πιο ήπιες
else
    d = zeros(8,1);
end


dy = zeros(40,1);

% q̇ = v
dy(1:8) = v;

% ----- Agent 1 -----
Iz1=0.96; Iz2=0.81; m1=0.2; m2=0.1; l1=0.5; l2=0.4; g=9.81; k1=1; k2=1;
c12 = cos(q(1)+q(2)); s2 = sin(q(2));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*cos(q(2)));
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*cos(q(2))); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4;                     M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [-c*v(2) + k1,   -c*(v(1)+v(2));
        c*v(1),         k2];
G1  = [0.5*m1*g*l1*cos(q(1)) + m2*g*(l1*cos(q(1)) + 0.5*l2*c12);
       0.5*m2*g*l2*c12];
dy(9:10) = M \ (u(1:2) + d(1:2) - C1*[v(1); v(2)] - G1);

% ----- Agent 2 -----
Iz1=0.6;  Iz2=1.1; m1=0.12; m2=0.24; l1=0.3; l2=0.6; k1=0.6; k2=1.1;
c12 = cos(q(3)+q(4)); s2 = sin(q(4));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*cos(q(4)));
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*cos(q(4))); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4;                     M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [-c*v(4) + k1,   -c*(v(3)+v(4));
        c*v(3),         k2];
G1  = [0.5*m1*9.81*l1*cos(q(3)) + m2*9.81*(l1*cos(q(3)) + 0.5*l2*c12);
       0.5*m2*9.81*l2*c12];
dy(11:12) = M \ (u(3:4) + d(3:4) - C1*[v(3); v(4)] - G1);

% ----- Agent 3 -----
Iz1=0.8;  Iz2=0.6; m1=0.16; m2=0.12; l1=0.4; l2=0.3; k1=0.8; k2=0.6;
c12 = cos(q(5)+q(6)); s2 = sin(q(6));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*cos(q(6)));
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*cos(q(6))); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4;                     M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [-c*v(6) + k1,   -c*(v(5)+v(6));
        c*v(5),         k2];
G1  = [0.5*m1*9.81*l1*cos(q(5)) + m2*9.81*(l1*cos(q(5)) + 0.5*l2*c12);
       0.5*m2*9.81*l2*c12];
dy(13:14) = M \ (u(5:6) + d(5:6) - C1*[v(5); v(6)] - G1);

% ----- Agent 4 -----
Iz1=1.1;  Iz2=0.8; m1=0.24; m2=0.16; l1=0.6; l2=0.4; k1=1.1; k2=0.8;
c12 = cos(q(7)+q(8)); s2 = sin(q(8));
M11 = Iz1+Iz2 + m1*(l1^2)/4 + m2*(l1^2 + (l2^2)/4 + l1*l2*cos(q(8)));
M12 = Iz2 + m2*((l2^2)/4 + 0.5*l1*l2*cos(q(8))); M21 = M12;
M22 = Iz2 + m2*(l2^2)/4;                     M = [M11 M12; M21 M22];
c   = 0.5*m2*l1*l2*s2;
C1  = [-c*v(8) + k1,   -c*(v(7)+v(8));
        c*v(7),         k2];
G1  = [0.5*m1*9.81*l1*cos(q(7)) + m2*9.81*(l1*cos(q(7)) + 0.5*l2*c12);
       0.5*m2*9.81*l2*c12];
dy(15:16) = M \ (u(7:8) + d(7:8) - C1*[v(7); v(8)] - G1);

%parathrhths
% \dot{\eta} = S\eta  - μ2 (L ⊗ I_2) \eta   ((3b))
deta = vhat - mu2 * (kron(L, eye(2)) * eta);

% \dot{S} = - μ1 (L ⊗ I_4) vec(S)    ((3a))
dS_total = -mu1 * (kron(L, eye(4)) * S_total);

dy(17:24) = deta;
dy(25:40) = dS_total;

end


