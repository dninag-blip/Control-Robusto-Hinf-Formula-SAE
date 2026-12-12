
%% SINTESIS H INFINITO - FORMULA SAE ELECTRICO
% Vehiculo de referencia: UPS Racing Team
% Suspension individual delantera
% Requiere modelo_sae_08.m ejecutado previamente

clear;
clc;
close all;

format short g;

%% 1. CARGAR MODELO NOMINAL

load('modelo_sae.mat');

assert(aprobado == 1, ...
    'El modelo nominal no ha sido aprobado.');

%% 2. PONDERACIONES INICIALES

% Escalas de normalizacion propuestas
% No representan limites fisicos certificados

aref = 1;
dref = 0.010;
Fzref = Fz0;
vref = Fz0;

Wa = 1/aref;
Ws = 1/dref;
Wt = 1/Fzref;
Wv = 1/vref;

W = diag([Wa Ws Wt Wv]);

% Normalizacion de la perturbacion

Ar = 0.002;
fr = 2;

wref = 2*pi*fr*Ar;

fprintf('\n========================================\n');
fprintf(' PONDERACIONES INICIALES FORMULA SAE\n');
fprintf('========================================\n');

fprintf('Wa = %.8f\n',Wa);
fprintf('Ws = %.8f\n',Ws);
fprintf('Wt = %.8f\n',Wt);
fprintf('Wv = %.8f\n',Wv);
fprintf('wref = %.8f m/s\n',wref);

%% 3. PLANTA GENERALIZADA

% Salidas ponderadas

Cz = W*Cq;

Dzv = W*Dqv;

% Entradas: [d; v]
% Salidas: [z; y]

Bgen = [Ep*wref Bv];

Cgen = [Cz; Cy];

Dgen = [zeros(4,1) Dzv; zeros(2,2)];

Pd = ss(Ap,Bgen,Cgen,Dgen);

fprintf('\nDimensiones de la planta generalizada:\n');

fprintf('Estados: %d\n',size(Ap,1));
fprintf('Entradas: %d\n',size(Pd,2));
fprintf('Salidas: %d\n',size(Pd,1));

fprintf('Rango D12: %d\n',rank(Dzv));
fprintf('Rango D21: %d\n',rank(zeros(2,1)));

%% 4. SINTESIS DEL CONTROLADOR

nmeas = 2;
ncont = 1;

% Se conserva la regularizacion predeterminada

[K,CL,gamma] = hinfsyn(Pd,nmeas,ncont);

assert(~isempty(K) && isfinite(gamma), ...
    'No se obtuvo un controlador valido.');

[Ak,Bk,Ck,Dk] = ssdata(K);

nk = size(Ak,1);

%% 5. CONSTRUCCION DEL LAZO CERRADO ORIGINAL

% Ley de control: v = K*y

Acl = [Ap+Bv*Dk*Cy Bv*Ck; Bk*Cy Ak];

Bcl = [Ep*wref; zeros(nk,1)];

Ccl = [Cz+Dzv*Dk*Cy Dzv*Ck];

Dcl = zeros(4,1);

Tcl = ss(Acl,Bcl,Ccl,Dcl);

%% 6. VERIFICACION DE ESTABILIDAD INTERNA

polos_cl = eig(Acl);

polo_dominante = max(real(polos_cl));

estable_cl = all(real(polos_cl)<0);

fprintf('\n========================================\n');
fprintf(' ESTABILIDAD DEL SISTEMA CONTROLADO\n');
fprintf('========================================\n');

fprintf('Orden del controlador: %d\n',nk);

fprintf('Orden del lazo cerrado: %d\n', ...
    size(Acl,1));

fprintf('Polo dominante: %.10f\n', ...
    polo_dominante);

fprintf('Estabilidad interna: %d\n',estable_cl);

fprintf('\nPolos del lazo cerrado:\n');
disp(polos_cl);

if ~estable_cl

    error('El sistema interconectado no es estable.');

end

% Identificacion de dinamicas rapidas

polo_rapido = max(abs(polos_cl));

fprintf('Mayor magnitud de polo: %.8e rad/s\n', ...
    polo_rapido);

%% 7. SISTEMA PASIVO DE REFERENCIA

% Se utilizan las mismas ponderaciones
% y normalizacion de la perturbacion

Tpas = ss(Ap,Ep*wref,Cz,zeros(4,1));

%% 8. VERIFICACION DE LA NORMA H INFINITO

tol_norma = 1e-6;

[gamma_pas,wp_pas] = hinfnorm(Tpas,tol_norma);

[gamma_cl,wp_cl] = hinfnorm(Tcl,tol_norma);

gamma_lft = hinfnorm(CL,tol_norma);

assert(all(isfinite([gamma_pas gamma_cl gamma_lft])), ...
    'No se obtuvieron normas finitas.');

error_gamma = 100*abs(gamma-gamma_cl)/gamma_cl;

error_lft = 100*abs(gamma_lft-gamma_cl)/gamma_cl;

mejora_norma = 100*(1-gamma_cl/gamma_pas);

fprintf('\n========================================\n');
fprintf(' RESULTADOS DE LA SINTESIS H INFINITO\n');
fprintf('========================================\n');

fprintf('Gamma hinfsyn: %.10f\n',gamma);

fprintf('Gamma CL de hinfsyn: %.10f\n',gamma_lft);

fprintf('Gamma verificada: %.10f\n',gamma_cl);

fprintf('Gamma pasiva: %.10f\n',gamma_pas);

fprintf('Diferencia hinfsyn-verificacion: %.8f %%\n', ...
    error_gamma);

fprintf('Diferencia CL-modelo original: %.8f %%\n', ...
    error_lft);

fprintf('Reduccion norma ponderada: %.6f %%\n', ...
    mejora_norma);

fprintf('Frecuencia maxima pasiva: %.6f Hz\n', ...
    wp_pas/(2*pi));

fprintf('Frecuencia maxima controlada: %.6f Hz\n', ...
    wp_cl/(2*pi));

%% 9. COMPARACION FRECUENCIAL

% Malla inicial y frecuencias de los maximos

f = logspace(-2,3,10000);

fpeaks = [wp_pas wp_cl]/(2*pi);

fpeaks = fpeaks(isfinite(fpeaks) & fpeaks>0);

f = unique(sort([f fpeaks]));

omega = 2*pi*f;

% Los sistemas tienen una entrada y cuatro salidas.
% Su valor singular es la norma euclidiana de
% la respuesta frecuencial.

Hpas = freqresp(Tpas,omega);

Hcl = freqresp(Tcl,omega);

sigma_pas = squeeze(sqrt(sum(abs(Hpas).^2,1)));

sigma_cl = squeeze(sqrt(sum(abs(Hcl).^2,1)));

figure('Color','w');

semilogx(f,sigma_pas,'k','LineWidth',1.7);

hold on;

semilogx(f,sigma_cl,'b','LineWidth',1.7);

yline(gamma_pas,'--k','HandleVisibility','off');

yline(gamma_cl,'--b','HandleVisibility','off');

grid on;

xlabel('Frecuencia (Hz)');

ylabel('Ganancia singular ponderada');

title('Comparacion frecuencial - Formula SAE');

legend('Suspension pasiva','Control H infinito', ...
    'Location','best');

exportgraphics(gcf,'comparacion_hinf_sae.png', ...
    'Resolution',300);

%% 10. EVALUACION PRELIMINAR

% Criterio numerico propuesto para concordancia
% de las normas de ambas interconexiones

coherencia_normas = error_lft <= 0.1;

candidato = estable_cl && coherencia_normas ...
    && gamma_cl < gamma_pas;

fprintf('\n========================================\n');
fprintf(' EVALUACION PRELIMINAR\n');
fprintf('========================================\n');

if candidato

    fprintf('Controlador candidato: ADMISIBLE\n');

else

    fprintf('Controlador candidato: REQUIERE REVISION\n');

end

fprintf('Pendiente: evaluacion temporal y fisica.\n');

%% 11. GUARDAR RESULTADOS

save('controlador_hinf_sae.mat', ...
    'K','CL','Pd','Tcl','Tpas', ...
    'Ak','Bk','Ck','Dk', ...
    'Acl','Bcl','Ccl','Dcl', ...
    'Wa','Ws','Wt','Wv','W','wref', ...
    'aref','dref','Fzref','vref','Ar','fr', ...
    'Cz','Dzv','gamma','gamma_cl','gamma_pas', ...
    'gamma_lft','wp_pas','wp_cl', ...
    'polos_cl','polo_dominante','polo_rapido', ...
    'estable_cl','error_gamma','error_lft', ...
    'mejora_norma','coherencia_normas','candidato');

fprintf('\nArchivos generados:\n');

fprintf('controlador_hinf_sae.mat\n');

fprintf('comparacion_hinf_sae.png\n');
