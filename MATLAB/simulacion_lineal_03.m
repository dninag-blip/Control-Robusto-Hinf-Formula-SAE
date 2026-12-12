
%% SIMULACION LINEAL - INOVE 1:5
% Comparacion entre suspension pasiva y H infinito ideal

clear;
clc;
close all;

%% 1. CARGAR MODELO Y CONTROLADOR

load('modelo_inove.mat');
load('controlador_hinf.mat');

nk = size(Ak,1);

%% 2. VERIFICACION ADICIONAL DE LA NORMA

tol = 1e-6;

[gamma_preciso,wpico] = hinfnorm(Tzd,tol);

gamma_CL = hinfnorm(CL,tol);

Tpas = ss(Ap,Ep*w_ref,W*Cq,zeros(4,1));

gamma_pas_preciso = hinfnorm(Tpas,tol);

fver = logspace(-4,4,20000);

H = squeeze(freqresp(Tzd,2*pi*fver));

ganancia = sqrt(sum(abs(H).^2,1));

[gamma_malla,ind] = max(ganancia);

fprintf('\n====================================\n');
fprintf('VERIFICACION DE LA NORMA H INFINITO\n');
fprintf('====================================\n');

fprintf('Gamma hinfnorm: %.8f\n',gamma_preciso);

fprintf('Gamma de CL: %.8f\n',gamma_CL);

fprintf('Gamma malla: %.8f\n',gamma_malla);

fprintf('Gamma pasivo: %.8f\n',gamma_pas_preciso);

fprintf('Frecuencia pico hinfnorm: %.6f Hz\n',...
    wpico/(2*pi));

fprintf('Frecuencia pico malla: %.6f Hz\n',...
    fver(ind));

%% 3. MODELOS CON SALIDAS FISICAS

% Entradas: velocidad real de carretera w
%
% Salidas:
% q1 = aceleracion carroceria [m/s^2]
% q2 = recorrido suspension [m]
% q3 = variacion carga vertical [N]
% q4 = fuerza ideal [N]

Gpas = ss(Ap,Ep,Cq,zeros(4,1));

Acl = [Ap+Bv*Dk*Cy, Bv*Ck;
       Bk*Cy,       Ak];

Bcl_fisico = [Ep;
              zeros(nk,1)];

Ccl_fisico = [Cq+Dqv*Dk*Cy, Dqv*Ck];

Ghinf = ss(Acl,...
           Bcl_fisico,...
           Ccl_fisico,...
           zeros(4,1));

assert(all(real(eig(Acl))<0),...
    'El lazo cerrado no es estable.');

%% 4. CONFIGURACION DE LOS ENSAYOS

Ar = 0.002;             % m

frecuencias = [1 2 4];  % Hz

dt = 0.0005;            % s

Tf = 60;                % s

t = (0:dt:Tf)';

% Ultimos 10 segundos, sin duplicar
% el extremo del ultimo periodo

idx = (t >= Tf-10) & (t < Tf);

% Tolerancia numerica de fuerza

tolF = 1e-6;            % N

%% 5. ALMACENAMIENTO DE RESULTADOS

N = numel(frecuencias);

RMSa_pas = zeros(N,1);
RMSa_h   = zeros(N,1);

Mejora_a = zeros(N,1);

Rec_pas = zeros(N,1);
Rec_h   = zeros(N,1);

RMSFz_pas = zeros(N,1);
RMSFz_h   = zeros(N,1);

Fzmin_pas = zeros(N,1);
Fzmin_h   = zeros(N,1);

Fmax_h = zeros(N,1);

NoFactible = zeros(N,1);

Error_dt = zeros(N,1);

%% 6. SIMULACION POR FRECUENCIA

for i = 1:N

    f = frecuencias(i);

    omega = 2*pi*f;

    % Perfil de carretera

    zr = Ar*sin(omega*t);

    w = Ar*omega*cos(omega*t);

    % Suspension pasiva

    qp = lsim(Gpas,w,t);

    % Suspension con H infinito ideal

    [qh,~,xh] = lsim(Ghinf,w,t);

    %% Aceleracion RMS

    RMSa_pas(i) = sqrt(mean(qp(idx,1).^2));

    RMSa_h(i) = sqrt(mean(qh(idx,1).^2));

    Mejora_a(i) = 100*...
        (RMSa_pas(i)-RMSa_h(i))/RMSa_pas(i);

    %% Recorrido maximo durante todo el ensayo

    Rec_pas(i) = 1000*max(abs(qp(:,2)));

    Rec_h(i) = 1000*max(abs(qh(:,2)));

    %% Variacion RMS de carga vertical

    RMSFz_pas(i) = sqrt(mean(qp(idx,3).^2));

    RMSFz_h(i) = sqrt(mean(qh(idx,3).^2));

    %% Carga vertical total

    Fzp = Fz0 + qp(:,3);

    Fzh = Fz0 + qh(:,3);

    Fzmin_pas(i) = min(Fzp);

    Fzmin_h(i) = min(Fzh);

    %% Fuerza ideal maxima

    v = qh(:,4);

    Fmax_h(i) = max(abs(v));

    %% Evaluacion preliminar de factibilidad ER

    % Estados mecanicos del modelo ideal

    zdef = xh(:,1);

    dzdef = xh(:,2)-xh(:,4);

    rho = tanh(k1*zdef+c1*dzdef);

    Fmin_ER = min(0,fc*rho);

    Fmax_ER = max(0,fc*rho);

    fuera = (v < Fmin_ER-tolF) | ...
            (v > Fmax_ER+tolF);

    NoFactible(i) = 100*mean(fuera(idx));

    %% Comprobacion del paso temporal

    t2 = (0:dt/2:Tf)';

    w2 = Ar*omega*cos(omega*t2);

    qh2 = lsim(Ghinf,w2,t2);

    idx2 = (t2 >= Tf-10) & (t2 < Tf);

    rms2 = sqrt(mean(qh2(idx2,1).^2));

    Error_dt(i) = 100*abs(...
        rms2-RMSa_h(i))/max(rms2,eps);

    %% GRAFICAS DEL ENSAYO DE 2 HZ

    if f == 2

        ventana = t >= Tf-2;

        figure('Color','w',...
               'Position',[100 100 1050 800]);

        tiledlayout(4,1,...
            'TileSpacing','compact',...
            'Padding','compact');

        % Aceleracion

        nexttile;

        plot(t(ventana),qp(ventana,1),...
            'k','LineWidth',1.2);

        hold on;

        plot(t(ventana),qh(ventana,1),...
            'b','LineWidth',1.2);

        grid on;

        ylabel('a_s [m/s^2]');

        legend('Pasiva','H infinito',...
            'Location','best');

        title('Comparacion temporal - 2 Hz');

        % Recorrido

        nexttile;

        plot(t(ventana),...
             1000*qp(ventana,2),...
             'k','LineWidth',1.2);

        hold on;

        plot(t(ventana),...
             1000*qh(ventana,2),...
             'b','LineWidth',1.2);

        grid on;

        ylabel('Recorrido [mm]');

        % Variacion de carga vertical

        nexttile;

        plot(t(ventana),qp(ventana,3),...
            'k','LineWidth',1.2);

        hold on;

        plot(t(ventana),qh(ventana,3),...
            'b','LineWidth',1.2);

        grid on;

        ylabel('\Delta F_z [N]');

        % Fuerza solicitada y envolvente ER

        nexttile;

        plot(t(ventana),v(ventana),...
            'b','LineWidth',1.3);

        hold on;

        plot(t(ventana),Fmin_ER(ventana),...
            'r--','LineWidth',1);

        plot(t(ventana),Fmax_ER(ventana),...
            'r--','LineWidth',1,...
            'HandleVisibility','off');

        grid on;

        ylabel('Fuerza [N]');

        xlabel('Tiempo [s]');

        legend('Fuerza ideal',...
               'Limites estacionarios ER',...
               'Location','best');

        exportgraphics(gcf,...
            'comparacion_temporal_2Hz.png',...
            'Resolution',300);

    end

end

%% 7. TABLA DE RESULTADOS

Resultados = table(...
    frecuencias(:),...
    RMSa_pas,...
    RMSa_h,...
    Mejora_a,...
    Rec_pas,...
    Rec_h,...
    RMSFz_pas,...
    RMSFz_h,...
    Fzmin_pas,...
    Fzmin_h,...
    Fmax_h,...
    NoFactible,...
    Error_dt,...
    'VariableNames',{...
    'Frecuencia_Hz',...
    'RMSa_pasiva',...
    'RMSa_Hinf',...
    'Mejora_aceleracion_pct',...
    'Recorrido_pasiva_mm',...
    'Recorrido_Hinf_mm',...
    'RMS_DeltaFz_pasiva_N',...
    'RMS_DeltaFz_Hinf_N',...
    'Fzmin_pasiva_N',...
    'Fzmin_Hinf_N',...
    'Fuerza_maxima_N',...
    'Fuera_intervalo_ER_pct',...
    'Diferencia_RMS_dt_pct'});

fprintf('\n====================================\n');
fprintf('RESULTADOS DE SIMULACION LINEAL\n');
fprintf('====================================\n');

disp(Resultados);

%% 8. COMPARACION DE ACELERACION RMS

figure('Color','w');

bar(frecuencias,[RMSa_pas RMSa_h]);

grid on;

xlabel('Frecuencia [Hz]');

ylabel('Aceleracion RMS [m/s^2]');

legend('Pasiva','H infinito',...
       'Location','best');

title('Comparacion de aceleracion RMS');

exportgraphics(gcf,...
    'comparacion_rms_inove.png',...
    'Resolution',300);

%% 9. VERIFICACION PRELIMINAR DE CONTACTO

if all(Fzmin_pas>0) && all(Fzmin_h>0)

    fprintf('\nContacto permanente: CUMPLE\n');

else

    fprintf('\nContacto permanente: NO CUMPLE\n');

end

%% 10. GUARDAR RESULTADOS

writetable(Resultados,...
    'resultados_simulacion_lineal.csv');

save('resultados_simulacion_lineal.mat',...
    'Resultados',...
    'frecuencias','Ar','dt','Tf',...
    'gamma_preciso','gamma_CL',...
    'gamma_pas_preciso');

fprintf('\nSimulacion lineal finalizada.\n');

fprintf(['Pendiente: validacion no lineal ER '...
         'y seleccion definitiva del controlador.\n']);
