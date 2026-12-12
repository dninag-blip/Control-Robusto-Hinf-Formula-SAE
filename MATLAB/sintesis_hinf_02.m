
%% SINTESIS DEL CONTROLADOR H INFINITO
% Proyecto: Suspension vehicular INOVE 1:5
% Sintesis nominal con ponderaciones constantes

clear;
clc;
close all;

%% 1. CARGAR MODELO NOMINAL

load('modelo_inove.mat');

nx = size(Ap,1);

%% 2. ESCALAS DE NORMALIZACION

a_ref  = 1;       % m/s^2
d_ref  = 0.002;   % m
Fz_ref = Fz0;     % N
v_ref  = fc;      % N

% Perturbacion sinusoidal de referencia
% Amplitud: 2 mm
% Frecuencia: 2 Hz

Ar = 0.002;       % m
fr = 2;           % Hz

w_ref = 2*pi*fr*Ar;

%% 3. IMPORTANCIA RELATIVA DE LOS OBJETIVOS

alpha_a = 1;
alpha_s = 1;
alpha_t = 1;
alpha_v = 1;

%% 4. FUNCIONES DE PONDERACION

Wa = alpha_a/a_ref;
Ws = alpha_s/d_ref;
Wt = alpha_t/Fz_ref;
Wv = alpha_v/v_ref;

W = diag([Wa Ws Wt Wv]);

Cz  = W*Cq;
Dzv = W*Dqv;

%% 5. CONSTRUCCION DE LA PLANTA GENERALIZADA

% Entradas:
% d = perturbacion normalizada
% v = fuerza ideal
%
% Salidas:
% z1 = aceleracion ponderada
% z2 = recorrido ponderado
% z3 = carga vertical ponderada
% z4 = esfuerzo de control ponderado
% y1 = deformacion de suspension
% y2 = velocidad relativa

B1 = Ep*w_ref;
B2 = Bv;

C1 = Cz;
C2 = Cy;

D11 = zeros(4,1);
D12 = Dzv;

D21 = zeros(2,1);
D22 = zeros(2,1);

Pd = ss(Ap,...
        [B1 B2],...
        [C1; C2],...
        [D11 D12;
         D21 D22]);

Pd.InputName = {'d','v'};

Pd.OutputName = {'z1','z2','z3','z4',...
                 'y1','y2'};

%% 6. SINTESIS H INFINITO

nmeas = 2;
ncont = 1;

% Se mantiene la regularizacion predeterminada
% del algoritmo hinfsyn.

[K,CL,gamma] = hinfsyn(Pd,nmeas,ncont);

assert(~isempty(K) && isfinite(gamma),...
    'No se obtuvo un controlador valido.');

%% 7. MATRICES DEL CONTROLADOR

[Ak,Bk,Ck,Dk] = ssdata(K);

nk = size(Ak,1);

%% 8. CONSTRUCCION INDEPENDIENTE DEL LAZO CERRADO

Acl = [Ap+Bv*Dk*Cy, Bv*Ck;
       Bk*Cy,       Ak];

Bcl = [Ep*w_ref;
       zeros(nk,1)];

Ccl = [Cz+Dzv*Dk*Cy, Dzv*Ck];

Dcl = zeros(4,1);

Tzd = ss(Acl,Bcl,Ccl,Dcl);

%% 9. VERIFICACION DE ESTABILIDAD

polos_cl = eig(Acl);

estable_cl = all(real(polos_cl)<0);

polo_dominante = max(real(polos_cl));

assert(estable_cl,...
    'El sistema interconectado no es estable.');

%% 10. VERIFICACION DE LA NORMA H INFINITO

[gamma_verificado,omega_pico] = hinfnorm(Tzd,1e-6);

%% 11. SUSPENSION PASIVA PONDERADA

Tzd_pasivo = ss(Ap,...
                Ep*w_ref,...
                Cz,...
                zeros(4,1));

gamma_pasivo = hinfnorm(Tzd_pasivo,1e-6);

mejora_norma = 100*...
    (gamma_pasivo-gamma_verificado)/gamma_pasivo;

%% 12. PRESENTACION DE RESULTADOS

fprintf('\n');
fprintf('========================================\n');
fprintf(' SINTESIS H INFINITO - INOVE 1:5\n');
fprintf('========================================\n');

fprintf('\nPONDERACIONES INICIALES:\n');

fprintf('Wa = %.8f\n',Wa);
fprintf('Ws = %.8f\n',Ws);
fprintf('Wt = %.8f\n',Wt);
fprintf('Wv = %.8f\n',Wv);

fprintf('\nw_ref = %.8f m/s\n',w_ref);

fprintf('\nPLANTA GENERALIZADA:\n');

fprintf('Numero de estados: %d\n',nx);
fprintf('Numero de entradas: %d\n',size(Pd,2));
fprintf('Numero de salidas: %d\n',size(Pd,1));

fprintf('Rango D12: %d\n',rank(D12));
fprintf('Rango D21: %d\n',rank(D21));

fprintf('\nCONTROLADOR OBTENIDO:\n');

fprintf('Orden del controlador: %d\n',nk);

fprintf('Gamma hinfsyn: %.8f\n',gamma);

fprintf('Gamma verificado: %.8f\n',...
    gamma_verificado);

fprintf('Gamma pasivo: %.8f\n',gamma_pasivo);

fprintf('Reduccion de la norma: %.4f %%\n',...
    mejora_norma);

fprintf('\nMATRIZ Ak:\n');
disp(Ak);

fprintf('MATRIZ Bk:\n');
disp(Bk);

fprintf('MATRIZ Ck:\n');
disp(Ck);

fprintf('MATRIZ Dk:\n');
disp(Dk);

fprintf('\nPOLOS DEL CONTROLADOR:\n');
disp(eig(Ak));

fprintf('\nPOLOS DEL LAZO CERRADO:\n');
disp(polos_cl);

fprintf('Estabilidad del lazo cerrado: %d\n',...
    estable_cl);

fprintf('Parte real del polo dominante: %.8f\n',...
    polo_dominante);

fprintf('Frecuencia del pico: %.8f Hz\n',...
    omega_pico/(2*pi));

%% 13. RESPUESTA FRECUENCIAL PONDERADA

f = logspace(-1,2,2000);

omega = 2*pi*f;

Hpas = squeeze(freqresp(Tzd_pasivo,omega));
Hcl  = squeeze(freqresp(Tzd,omega));

ganancia_pasiva = sqrt(sum(abs(Hpas).^2,1));

ganancia_control = sqrt(sum(abs(Hcl).^2,1));

figure('Color','w');

semilogx(f,ganancia_pasiva,...
    'k','LineWidth',1.5);

hold on;

semilogx(f,ganancia_control,...
    'b','LineWidth',1.5);

yline(gamma_pasivo,'k--',...
    'HandleVisibility','off');

yline(gamma_verificado,'b--',...
    'HandleVisibility','off');

grid on;
box on;

xlabel('Frecuencia [Hz]');

ylabel('Ganancia ponderada');

title('Comparacion de la norma H infinito');

legend('Suspension pasiva',...
       'Suspension con H infinito',...
       'Location','best');

exportgraphics(gcf,...
    'comparacion_norma_hinf.png',...
    'Resolution',300);

%% 14. POLOS DEL LAZO CERRADO

figure('Color','w');

plot(real(polos_cl),imag(polos_cl),...
    'bx','MarkerSize',10,'LineWidth',2);

hold on;

xline(0,'k--');
yline(0,'k:');

grid on;
box on;

xlabel('Parte real [s^{-1}]');

ylabel('Parte imaginaria [rad/s]');

title('Polos del sistema en lazo cerrado');

exportgraphics(gcf,...
    'polos_lazo_cerrado.png',...
    'Resolution',300);

%% 15. GUARDAR CONTROLADOR CANDIDATO

save('controlador_hinf.mat',...
    'K','CL','gamma',...
    'gamma_verificado','gamma_pasivo',...
    'Ak','Bk','Ck','Dk',...
    'Wa','Ws','Wt','Wv','W',...
    'a_ref','d_ref','Fz_ref','v_ref',...
    'w_ref','Pd','Tzd',...
    'Acl','Bcl','Ccl','Dcl',...
    'polos_cl','estable_cl',...
    'polo_dominante','mejora_norma');

fprintf('\nControlador candidato guardado.\n');

fprintf(['Pendiente: evaluacion temporal, '...
         'robustez y validacion ER.\n']);
