
%% EVALUACION TEMPORAL FORMULA SAE CON ANTI-WINDUP
% UPS Racing Team - Suspension delantera
%
% Configuraciones:
% 1. Suspension pasiva
% 2. Control H infinito ideal
% 3. Control H infinito semiactivo compensado
%
% Requiere:
% modelo_sae.mat
% controlador_hinf_sae.mat
%
% Referencia de parametros mecanicos:
% Arevalo et al. (2018)
% DOI: 10.17163/ings.n20.2018.09
%
% La compensacion anti-windup constituye
% una propuesta de diseno del presente estudio.

clear;
clc;
close all;

format short g;

%% 1. CARGAR MODELO Y CONTROLADOR

p = load('modelo_sae.mat');

k = load('controlador_hinf_sae.mat');

assert(p.aprobado, ...
    'El modelo nominal no ha sido aprobado.');

assert(k.candidato, ...
    'El controlador ideal requiere revision.');

assert(all(real(eig(k.Acl))<0), ...
    'El lazo cerrado ideal no es estable.');

%% 2. DIAGNOSTICO DEL CONTROLADOR ORIGINAL

fprintf('\n========================================\n');
fprintf(' CONTROLADOR H INFINITO ORIGINAL\n');
fprintf('========================================\n');

polos_originales = eig(k.Ak);

fprintf('\nPolos del controlador aislado:\n');

disp(polos_originales);

fprintf('Polo dominante aislado: %.10f\n', ...
    max(real(polos_originales)));

fprintf('Estabilidad del controlador aislado: %d\n', ...
    all(real(polos_originales)<0));

fprintf('Estabilidad del lazo cerrado ideal: %d\n', ...
    all(real(eig(k.Acl))<0));

%% 3. DISENO DE LA COMPENSACION ANTI-WINDUP

[V,Lambda] = eig(k.Ak);

lambda = diag(Lambda);

iu = find(real(lambda)>=0);

assert(numel(iu)==1, ...
    'Se esperaba un unico polo inestable.');

assert(abs(imag(lambda(iu)))<1e-8, ...
    'El polo inestable debe ser real.');

lambda_u = real(lambda(iu));

% Vector propio asociado al polo inestable

r = real(V(:,iu));

r = r/norm(r);

% Polo objetivo propuesto

lambda_obj = -lambda_u;

% Verificacion del modo respecto a la salida

ganancia_modo = k.Ck*r;

assert(abs(ganancia_modo)>1e-10*norm(k.Ck)*norm(r), ...
    'El modo no puede desplazarse con esta compensacion.');

% Ganancia anti-windup

Law = (lambda_u-lambda_obj)*r/ganancia_modo;

% Matrices internas compensadas

Aaw = k.Ak-Law*k.Ck;

Baw = k.Bk-Law*k.Dk;

polos_aw = eig(Aaw);

estable_aw = all(real(polos_aw)<0);

% Incorporar compensacion a la estructura

k.Law = Law;

k.Aaw = Aaw;

k.Baw = Baw;

fprintf('\n========================================\n');
fprintf(' COMPENSACION ANTI-WINDUP\n');
fprintf('========================================\n');

fprintf('Polo inestable original: %.10f\n', ...
    lambda_u);

fprintf('Polo objetivo: %.10f\n', ...
    lambda_obj);

fprintf('\nGANANCIA Law:\n');

disp(Law);

fprintf('\nPOLOS DE LA MATRIZ COMPENSADA:\n');

disp(polos_aw);

fprintf('Polo dominante compensado: %.10f\n', ...
    max(real(polos_aw)));

fprintf('Matriz interna compensada estable: %d\n', ...
    estable_aw);

assert(estable_aw, ...
    'La matriz interna compensada no es estable.');

fprintf('\nCompensacion interna: APROBADA\n');

%% 4. LIMITES DE AMORTIGUAMIENTO

% Limites propuestos a partir de las pendientes
% de baja velocidad del amortiguador original.
%
% No representan especificaciones certificadas
% de un actuador electronico instalado.

cmin = min(p.ccomp,p.cext)/p.MR^2;

cmax = max(p.ccomp,p.cext)/p.MR^2;

assert(cmin>0, ...
    'El amortiguamiento minimo debe ser positivo.');

assert(cmin<=p.cw && p.cw<=cmax, ...
    'El amortiguamiento nominal esta fuera del intervalo.');

fprintf('\n========================================\n');
fprintf(' MODELO SEMIACTIVO FORMULA SAE\n');
fprintf('========================================\n');

fprintf('cmin = %.6f Ns/m\n',cmin);

fprintf('cnom = %.6f Ns/m\n',p.cw);

fprintf('cmax = %.6f Ns/m\n',cmax);

%% 5. CONDICIONES DE SIMULACION

Ar = 0.002;

frecuencias = [1 2 4 6];

Tf = 150;

ventana = 10;

% Dos configuraciones numericas

dt1 = 0.001;

dt2 = 0.0005;

nf = numel(frecuencias);

% Criterios provisionales de diseno
% No son especificaciones certificadas.

limMejora = -0.1;

limRecorrido = 1.10;

limCarga = 1.05;

limNumerico = 0.1;

limVentana = 0.5;

tolPotencia = 1e-8;

%% 6. RESERVAR VARIABLES

% Columnas:
% 1 = pasiva
% 2 = H infinito ideal
% 3 = H infinito semiactiva compensada

rmsA = zeros(nf,3);

recorrido = zeros(nf,3);

rmsFz = zeros(nf,3);

Fzmin = zeros(nf,3);

mejora = zeros(nf,2);

errorNumerico = zeros(nf,1);

errorNumericoInterno = zeros(nf,1);

errorVentana = zeros(nf,1);

errorVentanaA = zeros(nf,1);

errorInterno = zeros(nf,1);

errorFuerzaVentana = zeros(nf,1);

maxEstadoControl = zeros(nf,1);

fueraIntervalo = zeros(nf,1);

errorFuerza = zeros(nf,1);

fuerzaSolicitadaMax = zeros(nf,1);

fuerzaAplicadaMax = zeros(nf,1);

potenciaMin = zeros(nf,1);

energia = zeros(nf,1);

admisible = false(nf,1);

% Criterios individuales de admisibilidad

cumpleRMS = false(nf,1);

cumpleRecorrido = false(nf,1);

cumpleCarga = false(nf,1);

cumpleContacto = false(nf,1);

cumpleNumerico = false(nf,1);

cumpleVentana = false(nf,1);

cumpleDisipacion = false(nf,1);

%% 7. ENSAYOS TEMPORALES

for j = 1:nf

    fr = frecuencias(j);

    fprintf('\n========================================\n');

    fprintf(' ENSAYO A %.1f Hz\n',fr);

    fprintf('========================================\n');

    %% Simulacion inicial

    R1 = simular_caso(p,k,cmin,cmax, ...
        Ar,fr,Tf,ventana,dt1,1e-7,1e-9,60);

    %% Simulacion refinada

    R2 = simular_caso(p,k,cmin,cmax, ...
        Ar,fr,Tf,ventana,dt2,1e-9,1e-11,120);

    %% Conservar resultados refinados

    rmsA(j,:) = R2.rmsA;

    recorrido(j,:) = R2.recorrido;

    rmsFz(j,:) = R2.rmsFz;

    Fzmin(j,:) = R2.Fzmin;

    %% Reduccion de aceleracion

    mejora(j,:) = 100*(1-rmsA(j,2:3)/rmsA(j,1));

    %% Verificacion numerica de aceleracion

    errA = 100*abs(R2.rmsA-R1.rmsA) ...
        ./max(abs(R2.rmsA),1e-12);

    errorNumerico(j) = max(errA);

    %% Verificacion numerica de estados internos

    errX = 100*abs(R2.rmsEstado-R1.rmsEstado) ...
        ./max(abs(R2.rmsEstado),1e-9);

    %% Verificacion numerica de fuerza solicitada

    errV = 100*abs(R2.rmsV-R1.rmsV) ...
        /max(abs(R2.rmsV),1e-9);

    errorNumericoInterno(j) = max([errX errV]);

    %% Convergencia entre ventanas consecutivas

    errorVentanaA(j) = R2.errorVentanaA;

    errorInterno(j) = R2.errorInterno;

    errorFuerzaVentana(j) = R2.errorFuerzaVentana;

    errorVentana(j) = max([ ...
        errorVentanaA(j), ...
        errorInterno(j), ...
        errorFuerzaVentana(j)]);

    maxEstadoControl(j) = R2.maxEstadoControl;

    %% Indicadores de fuerza y disipacion

    fueraIntervalo(j) = R2.fueraIntervalo;

    errorFuerza(j) = R2.errorFuerza;

    fuerzaSolicitadaMax(j) = R2.fuerzaSolicitadaMax;

    fuerzaAplicadaMax(j) = R2.fuerzaAplicadaMax;

    potenciaMin(j) = R2.potenciaMin;

    energia(j) = R2.energia;

    %% Criterios de admisibilidad

    cumpleRMS(j) = mejora(j,2)>=limMejora;

    cumpleRecorrido(j) = recorrido(j,3) ...
        <=limRecorrido*recorrido(j,1);

    cumpleCarga(j) = rmsFz(j,3) ...
        <=limCarga*rmsFz(j,1);

    cumpleContacto(j) = all(Fzmin(j,[1 3])>0);

    cumpleNumerico(j) = errorNumerico(j)<limNumerico ...
        && errorNumericoInterno(j)<limNumerico;

    cumpleVentana(j) = errorVentana(j)<=limVentana;

    cumpleDisipacion(j) = potenciaMin(j)>=-tolPotencia;

    admisible(j) = cumpleRMS(j) ...
        && cumpleRecorrido(j) ...
        && cumpleCarga(j) ...
        && cumpleContacto(j) ...
        && cumpleNumerico(j) ...
        && cumpleVentana(j) ...
        && cumpleDisipacion(j);

    %% Mostrar resultados del ensayo

    fprintf('RMS pasiva: %.8f m/s^2\n', ...
        rmsA(j,1));

    fprintf('RMS ideal: %.8f m/s^2\n', ...
        rmsA(j,2));

    fprintf('RMS semiactiva compensada: %.8f m/s^2\n', ...
        rmsA(j,3));

    fprintf('Mejora ideal: %.6f %%\n', ...
        mejora(j,1));

    fprintf('Mejora semiactiva: %.6f %%\n', ...
        mejora(j,2));

    fprintf('Error numerico aceleracion: %.8f %%\n', ...
        errorNumerico(j));

    fprintf('Error numerico interno: %.8f %%\n', ...
        errorNumericoInterno(j));

    fprintf('Error entre ventanas de aceleracion: %.8f %%\n', ...
        errorVentanaA(j));

    fprintf('Error interno del controlador: %.8f %%\n', ...
        errorInterno(j));

    fprintf('Error entre ventanas de fuerza: %.8f %%\n', ...
        errorFuerzaVentana(j));

    fprintf('Maximo estado interno: %.8e\n', ...
        maxEstadoControl(j));

    fprintf('Fuerza solicitada maxima: %.8e N\n', ...
        fuerzaSolicitadaMax(j));

    fprintf('Fuerza aplicada maxima: %.8e N\n', ...
        fuerzaAplicadaMax(j));

    fprintf('Fuerza fuera del intervalo: %.4f %%\n', ...
        fueraIntervalo(j));

    fprintf('Admisible: %d\n',admisible(j));

    %% Conservar respuesta de 6 Hz

    if fr==6

        respuesta6Hz = R2.trazas;

    end

end

%% 8. TABLA DE ACELERACION RMS

T_aceleracion = table( ...
    frecuencias(:), ...
    rmsA(:,1), ...
    rmsA(:,2), ...
    rmsA(:,3), ...
    mejora(:,1), ...
    mejora(:,2), ...
    'VariableNames',{'Hz', ...
    'RMS_Pasiva', ...
    'RMS_Ideal', ...
    'RMS_Semiactiva', ...
    'Mejora_Ideal_pct', ...
    'Mejora_Semiactiva_pct'});

%% 9. TABLA DE RECORRIDO

T_recorrido = table( ...
    frecuencias(:), ...
    1000*recorrido(:,1), ...
    1000*recorrido(:,2), ...
    1000*recorrido(:,3), ...
    recorrido(:,3)./recorrido(:,1), ...
    'VariableNames',{'Hz', ...
    'Pasiva_mm', ...
    'Ideal_mm', ...
    'Semiactiva_mm', ...
    'Relacion_SA_Pasiva'});

%% 10. TABLA DE CARGA VERTICAL

T_carga = table( ...
    frecuencias(:), ...
    rmsFz(:,1), ...
    rmsFz(:,2), ...
    rmsFz(:,3), ...
    Fzmin(:,1), ...
    Fzmin(:,2), ...
    Fzmin(:,3), ...
    'VariableNames',{'Hz', ...
    'RMS_Pasiva_N', ...
    'RMS_Ideal_N', ...
    'RMS_Semiactiva_N', ...
    'Min_Pasiva_N', ...
    'Min_Ideal_N', ...
    'Min_Semiactiva_N'});

%% 11. TABLA DE FUERZA Y DISIPACION

T_fuerza = table( ...
    frecuencias(:), ...
    fuerzaSolicitadaMax, ...
    fuerzaAplicadaMax, ...
    errorFuerza, ...
    fueraIntervalo, ...
    potenciaMin, ...
    energia, ...
    'VariableNames',{'Hz', ...
    'SolicitadaMax_N', ...
    'AplicadaMax_N', ...
    'ErrorRMS_N', ...
    'Fuera_pct', ...
    'PotenciaMin_W', ...
    'Energia_J'});

%% 12. TABLA DE VERIFICACION NUMERICA

T_validacion = table( ...
    frecuencias(:), ...
    errorNumerico, ...
    errorNumericoInterno, ...
    errorVentanaA, ...
    errorInterno, ...
    errorFuerzaVentana, ...
    maxEstadoControl, ...
    admisible, ...
    'VariableNames',{'Hz', ...
    'ErrorNumerico_pct', ...
    'ErrorNumericoInterno_pct', ...
    'ErrorVentanaA_pct', ...
    'ErrorEstado_pct', ...
    'ErrorVentanaFuerza_pct', ...
    'MaxEstadoControl', ...
    'Admisible'});

%% 13. TABLA DE CRITERIOS INDIVIDUALES

T_criterios = table( ...
    frecuencias(:), ...
    cumpleRMS, ...
    cumpleRecorrido, ...
    cumpleCarga, ...
    cumpleContacto, ...
    cumpleNumerico, ...
    cumpleVentana, ...
    cumpleDisipacion, ...
    admisible, ...
    'VariableNames',{'Hz', ...
    'Aceleracion', ...
    'Recorrido', ...
    'CargaVertical', ...
    'Contacto', ...
    'ConvergenciaNumerica', ...
    'RegimenPermanente', ...
    'Disipacion', ...
    'Admisible'});

%% 14. PRESENTACION DE RESULTADOS

fprintf('\n========================================\n');
fprintf(' RESULTADOS FINALES CON ANTI-WINDUP\n');
fprintf('========================================\n');

fprintf('\nACELERACION RMS\n');

disp(T_aceleracion);

fprintf('\nRECORRIDO MAXIMO\n');

disp(T_recorrido);

fprintf('\nCARGA VERTICAL\n');

disp(T_carga);

fprintf('\nFACTIBILIDAD Y DISIPACION\n');

disp(T_fuerza);

fprintf('\nVERIFICACION NUMERICA E INTERNA\n');

disp(T_validacion);

fprintf('\nCRITERIOS DE ADMISIBILIDAD\n');

disp(T_criterios);

mejoraMediaIdeal = mean(mejora(:,1));

mejoraMediaSA = mean(mejora(:,2));

mejoraMinSA = min(mejora(:,2));

ensayosAdmisibles = sum(admisible);

fprintf('\n========================================\n');
fprintf(' RESUMEN DE DESEMPENO\n');
fprintf('========================================\n');

fprintf('Mejora media ideal: %.6f %%\n', ...
    mejoraMediaIdeal);

fprintf('Mejora media semiactiva: %.6f %%\n', ...
    mejoraMediaSA);

fprintf('Mejora minima semiactiva: %.6f %%\n', ...
    mejoraMinSA);

fprintf('Ensayos admisibles: %d/%d\n', ...
    ensayosAdmisibles,nf);

fprintf('Mayor fuerza solicitada: %.8e N\n', ...
    max(fuerzaSolicitadaMax));

fprintf('Mayor fuerza aplicada: %.8e N\n', ...
    max(fuerzaAplicadaMax));

fprintf('Mayor porcentaje fuera del intervalo: %.4f %%\n', ...
    max(fueraIntervalo));

fprintf('Menor carga vertical semiactiva: %.6f N\n', ...
    min(Fzmin(:,3)));

fprintf('Mayor error numerico de aceleracion: %.8f %%\n', ...
    max(errorNumerico));

fprintf('Mayor error numerico interno: %.8f %%\n', ...
    max(errorNumericoInterno));

fprintf('Mayor error entre ventanas: %.8f %%\n', ...
    max(errorVentana));

%% 15. EVALUACION DEL CANDIDATO

candidato_aw = estable_aw && all(admisible);

if candidato_aw

    fprintf('\nCONTROLADOR COMPENSADO: ADMISIBLE\n');

    fprintf('Puede continuar a robustez parametrica.\n');

else

    fprintf('\nCONTROLADOR COMPENSADO: NO ADMISIBLE\n');

    fprintf('Revisar los criterios incumplidos.\n');

end

%% 16. GRAFICA COMPARATIVA A 6 Hz

R = respuesta6Hz;

figure('Color','w', ...
    'Position',[100 100 1400 800]);

tiledlayout(2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% Aceleracion de la masa suspendida

nexttile;

plot(R.t,R.a(:,1),'k','LineWidth',1.4);

hold on;

plot(R.t,R.a(:,2),'b','LineWidth',1.4);

plot(R.t,R.a(:,3),'r--','LineWidth',1.5);

grid on;

xlabel('Tiempo (s)');

ylabel('Aceleracion (m/s^2)');

title('Aceleracion de la masa suspendida');

legend('Pasiva', ...
    'H infinito ideal', ...
    'H infinito semiactiva AW', ...
    'Location','best');

%% Deformacion de suspension

nexttile;

plot(R.t,1000*R.zdef(:,1),'k','LineWidth',1.4);

hold on;

plot(R.t,1000*R.zdef(:,2),'b','LineWidth',1.4);

plot(R.t,1000*R.zdef(:,3),'r--','LineWidth',1.5);

grid on;

xlabel('Tiempo (s)');

ylabel('Deformacion (mm)');

title('Recorrido de suspension');

%% Carga vertical

nexttile;

plot(R.t,R.Fz(:,1),'k','LineWidth',1.4);

hold on;

plot(R.t,R.Fz(:,2),'b','LineWidth',1.4);

plot(R.t,R.Fz(:,3),'r--','LineWidth',1.5);

grid on;

xlabel('Tiempo (s)');

ylabel('Carga vertical (N)');

title('Contacto del neumatico');

%% Fuerza solicitada y realizable

nexttile;

plot(R.t,R.vsol,'b','LineWidth',1.4);

hold on;

plot(R.t,R.vreal,'r--','LineWidth',1.5);

plot(R.t,R.vmin,':k','LineWidth',1.0);

plot(R.t,R.vmax,':','Color',[0.4 0.4 0.4], ...
    'LineWidth',1.0);

grid on;

xlabel('Tiempo (s)');

ylabel('Fuerza adicional (N)');

title('Restricciones semiactivas con anti-windup');

legend('Solicitada', ...
    'Realizable', ...
    'Limite inferior', ...
    'Limite superior', ...
    'Location','best');

sgtitle('Evaluacion temporal Formula SAE con anti-windup - 6 Hz');

exportgraphics(gcf, ...
    'validacion_sae_6Hz_aw.png', ...
    'Resolution',300);

%% 17. GUARDAR RESULTADOS COMPENSADOS

save('resultados_simulacion_sae_aw.mat', ...
    'T_aceleracion', ...
    'T_recorrido', ...
    'T_carga', ...
    'T_fuerza', ...
    'T_validacion', ...
    'T_criterios', ...
    'frecuencias', ...
    'Ar', ...
    'Tf', ...
    'ventana', ...
    'dt1', ...
    'dt2', ...
    'cmin', ...
    'cmax', ...
    'rmsA', ...
    'recorrido', ...
    'rmsFz', ...
    'Fzmin', ...
    'mejora', ...
    'mejoraMediaIdeal', ...
    'mejoraMediaSA', ...
    'mejoraMinSA', ...
    'errorNumerico', ...
    'errorNumericoInterno', ...
    'errorVentana', ...
    'errorVentanaA', ...
    'errorInterno', ...
    'errorFuerzaVentana', ...
    'maxEstadoControl', ...
    'fueraIntervalo', ...
    'errorFuerza', ...
    'fuerzaSolicitadaMax', ...
    'fuerzaAplicadaMax', ...
    'potenciaMin', ...
    'energia', ...
    'admisible', ...
    'ensayosAdmisibles', ...
    'candidato_aw', ...
    'Law', ...
    'Aaw', ...
    'Baw', ...
    'polos_aw', ...
    'polos_originales', ...
    'lambda_u', ...
    'lambda_obj', ...
    'estable_aw', ...
    'limMejora', ...
    'limRecorrido', ...
    'limCarga', ...
    'limNumerico', ...
    'limVentana', ...
    'tolPotencia', ...
    'respuesta6Hz');

fprintf('\n========================================\n');
fprintf(' ARCHIVOS GENERADOS\n');
fprintf('========================================\n');

fprintf('resultados_simulacion_sae_aw.mat\n');

fprintf('validacion_sae_6Hz_aw.png\n');

fprintf('\nEvaluacion finalizada.\n');

%% =========================================
% FUNCIONES LOCALES
% =========================================

function R = simular_caso(p,k,cmin,cmax, ...
    Ar,fr,Tf,ventana,dt,rtol,atol,nstep)

    nk = size(k.Ak,1);

    N = round(Tf/dt);

    t = (0:N)'*dt;

    omega = 2*pi*fr;

    w = Ar*omega*cos(omega*t);

    %% 1. SISTEMA PASIVO

    Gpas = ss(p.Ap,p.Ep,eye(4),zeros(4,1));

    Xpas = lsim(Gpas,w,t);

    vpas = zeros(size(t));

    %% 2. SISTEMA H INFINITO IDEAL

    % Se conserva el controlador original.
    % La entrada es la perturbacion fisica w.

    Bideal = [p.Ep; zeros(nk,1)];

    Gideal = ss(k.Acl,Bideal, ...
        eye(4+nk),zeros(4+nk,1));

    Xideal = lsim(Gideal,w,t);

    Yideal = Xideal(:,1:4)*p.Cy';

    videal = Xideal(:,5:end)*k.Ck' ...
        +Yideal*k.Dk';

    %% 3. SISTEMA SEMIACTIVO COMPENSADO

    X0 = zeros(4+nk,1);

    opciones = odeset( ...
        'RelTol',rtol, ...
        'AbsTol',atol, ...
        'MaxStep',1/(nstep*fr));

    [ts,Xsa] = ode15s( ...
        @(tt,xx) dinamica_sa(tt,xx,p,k, ...
        cmin,cmax,Ar,omega), ...
        t,X0,opciones);

    assert(numel(ts)==numel(t), ...
        'La integracion no completo el ensayo.');

    assert(all(isfinite(Xpas(:))), ...
        'Estados pasivos no finitos.');

    assert(all(isfinite(Xideal(:))), ...
        'Estados ideales no finitos.');

    assert(all(isfinite(Xsa(:))), ...
        'Estados semiactivos no finitos.');

    %% 4. FUERZA SOLICITADA Y REALIZABLE

    Ysa = Xsa(:,1:4)*p.Cy';

    Xcontrol = Xsa(:,5:end);

    vsol = Xcontrol*k.Ck' ...
        +Ysa*k.Dk';

    vel = Xsa(:,2)-Xsa(:,4);

    v1 = (cmin-p.cw)*vel;

    v2 = (cmax-p.cw)*vel;

    vmin = min(v1,v2);

    vmax = max(v1,v2);

    vreal = min(vmax,max(vmin,vsol));

    assert(all(isfinite(vsol)), ...
        'La fuerza solicitada contiene valores no finitos.');

    assert(all(isfinite(vreal)), ...
        'La fuerza aplicada contiene valores no finitos.');

    %% 5. SALIDAS FISICAS

    Qpas = Xpas*p.Cq' ...
        +vpas*p.Dqv';

    Qideal = Xideal(:,1:4)*p.Cq' ...
        +videal*p.Dqv';

    Qsa = Xsa(:,1:4)*p.Cq' ...
        +vreal*p.Dqv';

    a = [Qpas(:,1) Qideal(:,1) Qsa(:,1)];

    zdef = [Qpas(:,2) Qideal(:,2) Qsa(:,2)];

    deltaFz = [Qpas(:,3) Qideal(:,3) Qsa(:,3)];

    Fz = p.Fz0+deltaFz;

    assert(all(isfinite(a(:))), ...
        'Aceleraciones no finitas.');

    assert(all(isfinite(zdef(:))), ...
        'Deformaciones no finitas.');

    assert(all(isfinite(Fz(:))), ...
        'Cargas verticales no finitas.');

    %% 6. VENTANAS DE EVALUACION

    % Ventana actual: [140,150) s
    % Ventana anterior: [130,140) s
    %
    % Se utilizan indices enteros para evitar
    % diferencias por redondeo temporal.

    Nv = round(ventana/dt);

    Nt = numel(t);

    idx = (Nt-Nv):(Nt-1);

    idxPrev = (Nt-2*Nv):(Nt-Nv-1);

    %% 7. ACELERACION RMS

    R.rmsA = sqrt(mean(a(idx,:).^2,1));

    rmsPrev = sqrt(mean(a(idxPrev,:).^2,1));

    R.errorVentanaA = max(100* ...
        abs(R.rmsA-rmsPrev) ...
        ./max(abs(R.rmsA),1e-12));

    %% 8. VERIFICACION INTERNA DEL CONTROLADOR

    % RMS individual de cada estado interno

    rmsXactual = vecnorm(Xcontrol(idx,:),2,1) ...
        /sqrt(numel(idx));

    rmsXprev = vecnorm(Xcontrol(idxPrev,:),2,1) ...
        /sqrt(numel(idxPrev));

    R.rmsEstado = rmsXactual;

    R.errorInterno = max(100* ...
        abs(rmsXactual-rmsXprev) ...
        ./max(abs(rmsXactual),1e-9));

    R.maxEstadoControl = max(abs(Xcontrol(:)));

    %% 9. CONVERGENCIA DE LA FUERZA SOLICITADA

    rmsVactual = norm(vsol(idx)) ...
        /sqrt(numel(idx));

    rmsVprev = norm(vsol(idxPrev)) ...
        /sqrt(numel(idxPrev));

    R.rmsV = rmsVactual;

    R.errorFuerzaVentana = 100* ...
        abs(rmsVactual-rmsVprev) ...
        /max(abs(rmsVactual),1e-9);

    R.errorVentana = max([ ...
        R.errorVentanaA, ...
        R.errorInterno, ...
        R.errorFuerzaVentana]);

    %% 10. RECORRIDO Y CARGA VERTICAL

    % Extremos durante todo el ensayo

    R.recorrido = max(abs(zdef),[],1);

    R.Fzmin = min(Fz,[],1);

    % RMS durante la ventana final

    R.rmsFz = sqrt(mean(deltaFz(idx,:).^2,1));

    %% 11. FACTIBILIDAD DE FUERZA

    epsF = 1e-6;

    fuera = vsol<vmin-epsF ...
        | vsol>vmax+epsF;

    R.fueraIntervalo = 100*mean(fuera(idx));

    R.errorFuerza = norm(vsol(idx)-vreal(idx)) ...
        /sqrt(numel(idx));

    R.fuerzaSolicitadaMax = max(abs(vsol(idx)));

    R.fuerzaAplicadaMax = max(abs(vreal(idx)));

    %% 12. DISIPACION MECANICA

    Fdamper = p.cw*vel+vreal;

    potencia = Fdamper.*vel;

    R.potenciaMin = min(potencia);

    idxEnergia = t>=Tf-ventana;

    R.energia = trapz(t(idxEnergia), ...
        potencia(idxEnergia));

    %% 13. TRAZAS DEL ULTIMO SEGUNDO

    it = t>=Tf-1;

    R.trazas.t = t(it);

    R.trazas.a = a(it,:);

    R.trazas.zdef = zdef(it,:);

    R.trazas.Fz = Fz(it,:);

    R.trazas.vsol = vsol(it);

    R.trazas.vreal = vreal(it);

    R.trazas.vmin = vmin(it);

    R.trazas.vmax = vmax(it);

end

%% =========================================
% DINAMICA SEMIACTIVA CON ANTI-WINDUP
% =========================================

function dX = dinamica_sa(t,X,p,k, ...
    cmin,cmax,Ar,omega)

    %% Estados mecanicos

    x = X(1:4);

    %% Estados internos del controlador

    xk = X(5:end);

    %% Mediciones

    y = p.Cy*x;

    %% Fuerza ideal solicitada

    v = k.Ck*xk+k.Dk*y;

    %% Velocidad relativa de suspension

    vel = x(2)-x(4);

    %% Intervalo de fuerza adicional realizable

    v1 = (cmin-p.cw)*vel;

    v2 = (cmax-p.cw)*vel;

    vmin = min(v1,v2);

    vmax = max(v1,v2);

    %% Proyeccion de la fuerza ideal

    vreal = min(vmax,max(vmin,v));

    %% Perturbacion de carretera

    w = Ar*omega*cos(omega*t);

    %% Dinamica mecanica

    dx = p.Ap*x ...
        +p.Bv*vreal ...
        +p.Ep*w;

    %% Dinamica interna compensada
    %
    % Ecuacion anti-windup:
    %
    % dxk = Ak*xk + Bk*y + Law*(vreal-v)
    %
    % Forma equivalente:
    %
    % dxk = (Ak-Law*Ck)*xk
    %     + (Bk-Law*Dk)*y
    %     + Law*vreal

    dxk = k.Aaw*xk ...
        +k.Baw*y ...
        +k.Law*vreal;

    %% Sistema aumentado

    dX = [dx; dxk];

end
