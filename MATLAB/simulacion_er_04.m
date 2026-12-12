
%% VALIDACION NO LINEAL ER - INOVE 1:5
% Comparacion:
% 1. Suspension pasiva
% 2. H infinito ideal
% 3. H infinito con amortiguador ER
%
% Referencia del modelo ER:
% Pham et al. (2022)
% DOI: 10.3311/PPtr.20076

clear;
clc;
close all;

%% 1. CARGAR MODELO Y CONTROLADOR

M = load('modelo_inove.mat');

K = load('controlador_hinf.mat');

S = load('resultados_simulacion_lineal.mat');

Ap = M.Ap;
Bv = M.Bv;
Ep = M.Ep;

Cy = M.Cy;
Cq = M.Cq;
Dqv = M.Dqv;

Ak = K.Ak;
Bk = K.Bk;
Ck = K.Ck;
Dk = K.Dk;

nk = size(Ak,1);

%% 2. MODELOS DE REFERENCIA

% Suspension pasiva

Gpas = ss(Ap,Ep,Cq,zeros(4,1));

% Suspension H infinito ideal

Acl = [Ap+Bv*Dk*Cy, Bv*Ck;
       Bk*Cy,       Ak];

Bcl = [Ep;
       zeros(nk,1)];

Ccl = [Cq+Dqv*Dk*Cy, Dqv*Ck];

Gideal = ss(Acl,Bcl,Ccl,zeros(4,1));

%% 3. CONFIGURACION DE SIMULACION

Ar = S.Ar;

frecuencias = S.frecuencias;

Tf = S.Tf;

dt = S.dt;

t = (0:dt:Tf)';

idx = (t >= Tf-10) & (t < Tf);

tolF = 1e-6;       % N

% Parametros para integracion no lineal

P.Ap = Ap;
P.Bv = Bv;
P.Ep = Ep;
P.Cy = Cy;

P.Ak = Ak;
P.Bk = Bk;
P.Ck = Ck;
P.Dk = Dk;

P.fc  = M.fc;
P.k1  = M.k1;
P.c1  = M.c1;
P.tau = M.tau;

P.tolF = tolF;

P.nk = nk;

%% 4. ALMACENAMIENTO

N = numel(frecuencias);

RMS_pas = zeros(N,1);

RMS_ideal = zeros(N,1);

RMS_ER = zeros(N,1);

Mejora_ideal = zeros(N,1);

Mejora_ER = zeros(N,1);

Rec_ER = zeros(N,1);

RMS_DeltaFz_ER = zeros(N,1);

Fzmin_ER = zeros(N,1);

Vmax = zeros(N,1);

FERmax = zeros(N,1);

ErrorF_RMS = zeros(N,1);

Fuera_ER = zeros(N,1);

Error_dt = zeros(N,1);

%% 5. ENSAYOS POR FRECUENCIA

for i = 1:N

    f = frecuencias(i);

    omega = 2*pi*f;

    fprintf('\nSimulacion a %.1f Hz\n',f);

    % Perturbacion de carretera

    w = Ar*omega*cos(omega*t);

    %% 5.1 SUSPENSION PASIVA

    qp = lsim(Gpas,w,t);

    %% 5.2 CONTROL IDEAL

    qi = lsim(Gideal,w,t);

    %% 5.3 MODELO NO LINEAL ER

    [X,v,u,FER,Fmin,Fmax] = ...
        simular_ER(t,Ar,f,P);

    % Primeros cuatro estados mecanicos

    x = X(:,1:4);

    % Variables fisicas reales

    qER = x*Cq.' + FER*Dqv.';

    %% 5.4 ACELERACION RMS

    RMS_pas(i) = ...
        sqrt(mean(qp(idx,1).^2));

    RMS_ideal(i) = ...
        sqrt(mean(qi(idx,1).^2));

    RMS_ER(i) = ...
        sqrt(mean(qER(idx,1).^2));

    Mejora_ideal(i) = 100*...
        (1-RMS_ideal(i)/RMS_pas(i));

    Mejora_ER(i) = 100*...
        (1-RMS_ER(i)/RMS_pas(i));

    %% 5.5 RECORRIDO Y CARGA VERTICAL

    Rec_ER(i) = ...
        1000*max(abs(qER(:,2)));

    RMS_DeltaFz_ER(i) = ...
        sqrt(mean(qER(idx,3).^2));

    Fz = M.Fz0 + qER(:,3);

    Fzmin_ER(i) = min(Fz);

    %% 5.6 FUERZA SOLICITADA Y EFECTIVA

    Vmax(i) = max(abs(v));

    FERmax(i) = max(abs(FER));

    ErrorF_RMS(i) = ...
        sqrt(mean((v(idx)-FER(idx)).^2));

    fuera = (v < Fmin-tolF) | ...
            (v > Fmax+tolF);

    Fuera_ER(i) = 100*mean(fuera(idx));

    %% 5.7 VERIFICACION PWM

    assert(all(u >= 0 & u <= 1),...
        'PWM fuera del intervalo permitido.');

    %% 5.8 VERIFICACION DEL PASO TEMPORAL

    t2 = (0:dt/2:Tf)';

    X2 = simular_ER(t2,Ar,f,P);

    qER2 = X2(:,1:4)*Cq.' + ...
           X2(:,5)*Dqv.';

    idx2 = (t2 >= Tf-10) & (t2 < Tf);

    RMS2 = sqrt(mean(qER2(idx2,1).^2));

    Error_dt(i) = 100*...
        abs(RMS2-RMS_ER(i))/max(RMS2,eps);

    %% 5.9 GRAFICA REPRESENTATIVA A 2 HZ

    if f == 2

        ventana = t >= Tf-2;

        figure('Color','w',...
            'Position',[100 50 1100 850]);

        tiledlayout(5,1,...
            'TileSpacing','compact',...
            'Padding','compact');

        % Aceleracion

        nexttile;

        plot(t(ventana),qp(ventana,1),...
            'k','LineWidth',1.2);

        hold on;

        plot(t(ventana),qi(ventana,1),...
            'b','LineWidth',1.2);

        plot(t(ventana),qER(ventana,1),...
            'r','LineWidth',1.2);

        grid on;

        ylabel('a_s [m/s^2]');

        legend('Pasiva','H infinito ideal',...
            'H infinito + ER',...
            'Location','best');

        title('Validacion semiactiva - 2 Hz');

        % Recorrido

        nexttile;

        plot(t(ventana),1000*qp(ventana,2),...
            'k','LineWidth',1.2);

        hold on;

        plot(t(ventana),1000*qi(ventana,2),...
            'b','LineWidth',1.2);

        plot(t(ventana),1000*qER(ventana,2),...
            'r','LineWidth',1.2);

        grid on;

        ylabel('Recorrido [mm]');

        % Variacion de carga vertical

        nexttile;

        plot(t(ventana),qp(ventana,3),...
            'k','LineWidth',1.2);

        hold on;

        plot(t(ventana),qi(ventana,3),...
            'b','LineWidth',1.2);

        plot(t(ventana),qER(ventana,3),...
            'r','LineWidth',1.2);

        grid on;

        ylabel('\Delta F_z [N]');

        % Fuerza solicitada y efectiva

        nexttile;

        plot(t(ventana),v(ventana),...
            'b','LineWidth',1.2);

        hold on;

        plot(t(ventana),FER(ventana),...
            'r','LineWidth',1.2);

        grid on;

        ylabel('Fuerza [N]');

        legend('Solicitada v','Efectiva ER',...
            'Location','best');

        % Ciclo de trabajo PWM

        nexttile;

        plot(t(ventana),100*u(ventana),...
            'Color',[0 0.5 0],...
            'LineWidth',1.2);

        grid on;

        ylim([-5 105]);

        ylabel('PWM [%]');

        xlabel('Tiempo [s]');

        exportgraphics(gcf,...
            'validacion_er_2Hz.png',...
            'Resolution',300);

    end

end

%% 6. TABLA COMPARATIVA

Resultados_ER = table(...
    frecuencias(:),...
    RMS_pas,...
    RMS_ideal,...
    RMS_ER,...
    Mejora_ideal,...
    Mejora_ER,...
    Rec_ER,...
    RMS_DeltaFz_ER,...
    Fzmin_ER,...
    Vmax,...
    FERmax,...
    ErrorF_RMS,...
    Fuera_ER,...
    Error_dt,...
    'VariableNames',{...
    'Frecuencia_Hz',...
    'RMS_pasiva',...
    'RMS_ideal',...
    'RMS_ER',...
    'Mejora_ideal_pct',...
    'Mejora_ER_pct',...
    'Recorrido_ER_mm',...
    'RMS_DeltaFz_ER_N',...
    'Fzmin_ER_N',...
    'Fuerza_solicitada_max_N',...
    'Fuerza_ER_max_N',...
    'Error_fuerza_RMS_N',...
    'Fuera_intervalo_ER_pct',...
    'Diferencia_RMS_dt_pct'});

fprintf('\n====================================\n');
fprintf('VALIDACION NO LINEAL ER\n');
fprintf('====================================\n');

disp(Resultados_ER);

if all(Fzmin_ER>0)

    fprintf('Contacto permanente ER: CUMPLE\n');

else

    fprintf('Contacto permanente ER: NO CUMPLE\n');

end

%% 7. COMPARACION DE ACELERACION RMS

figure('Color','w');

bar(frecuencias,...
    [RMS_pas RMS_ideal RMS_ER]);

grid on;

xlabel('Frecuencia [Hz]');

ylabel('Aceleracion RMS [m/s^2]');

legend('Pasiva','H infinito ideal',...
    'H infinito + ER',...
    'Location','best');

title('Comparacion de los tres sistemas');

exportgraphics(gcf,...
    'comparacion_tres_sistemas.png',...
    'Resolution',300);

%% 8. GUARDAR RESULTADOS

writetable(Resultados_ER,...
    'resultados_validacion_er.csv');

save('resultados_validacion_er.mat',...
    'Resultados_ER','Ar','dt','Tf',...
    'frecuencias');

fprintf('\nValidacion ER finalizada.\n');

%% ======================================
% FUNCIONES LOCALES
% =======================================

function [X,v,u,FER,Fmin,Fmax] = ...
    simular_ER(t,Ar,f,P)

    h = t(2)-t(1);

    N = numel(t);

    % Estados:
    % X(1:4) = estados mecanicos
    % X(5)   = fuerza controlable ER
    % X(6:end) = estados controlador

    X = zeros(N,5+P.nk);

    omega = 2*pi*f;

    % Integracion Runge-Kutta de cuarto orden

    for k = 1:N-1

        x = X(k,:).';

        tk = t(k);

        r1 = dinamica_ER(tk,x,Ar,omega,P);

        r2 = dinamica_ER(tk+h/2,...
            x+h*r1/2,Ar,omega,P);

        r3 = dinamica_ER(tk+h/2,...
            x+h*r2/2,Ar,omega,P);

        r4 = dinamica_ER(tk+h,...
            x+h*r3,Ar,omega,P);

        X(k+1,:) = ...
            (x+h*(r1+2*r2+2*r3+r4)/6).';

    end

    assert(all(isfinite(X(:))),...
        'Estados no finitos. Revisar integracion.');

    % Si solo se solicitan los estados,
    % no se reconstruyen las demas senales.

    if nargout == 1
        return;
    end

    % Reconstruccion de senales

    x = X(:,1:4);

    xK = X(:,6:end);

    y = x*P.Cy.';

    v = xK*P.Ck.' + y*P.Dk.';

    FER = X(:,5);

    rho = tanh(P.k1*x(:,1) + ...
          P.c1*(x(:,2)-x(:,4)));

    capacidad = P.fc*rho;

    Fmin = min(0,capacidad);

    Fmax = max(0,capacidad);

    vlim = min(Fmax,max(Fmin,v));

    u = zeros(N,1);

    ind = abs(capacidad)>P.tolF;

    u(ind) = vlim(ind)./capacidad(ind);

    u = min(1,max(0,u));

end

%% ECUACIONES DIFERENCIALES

function dX = dinamica_ER(t,X,Ar,omega,P)

    x = X(1:4);

    FER = X(5);

    xK = X(6:end);

    % Salidas medidas

    y = P.Cy*x;

    % Controlador H infinito

    dxK = P.Ak*xK + P.Bk*y;

    v = P.Ck*xK + P.Dk*y;

    % Caracteristica no lineal ER

    rho = tanh(P.k1*x(1) + ...
          P.c1*(x(2)-x(4)));

    capacidad = P.fc*rho;

    % Intervalo estacionario de fuerza

    Fmin = min(0,capacidad);

    Fmax = max(0,capacidad);

    % Proyeccion de fuerza ideal

    vlim = min(Fmax,max(Fmin,v));

    % Adaptacion fuerza-PWM

    if abs(capacidad)>P.tolF

        u = vlim/capacidad;

    else

        u = 0;

    end

    u = min(1,max(0,u));

    % Dinamica interna del amortiguador

    dFER = (-FER+capacidad*u)/P.tau;

    % Perturbacion de carretera

    w = Ar*omega*cos(omega*t);

    % Dinamica mecanica con fuerza ER efectiva

    dx = P.Ap*x + P.Bv*FER + P.Ep*w;

    % Sistema ampliado

    dX = [dx;
          dFER;
          dxK];

end
