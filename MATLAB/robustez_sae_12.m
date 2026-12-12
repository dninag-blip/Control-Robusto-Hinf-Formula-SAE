
%% ROBUSTEZ PARAMETRICA - FORMULA SAE ELECTRICO
% UPS Racing Team - Suspension delantera
%
% Evaluacion principal:
% Controlador H infinito ideal del codigo 09.
%
% Evaluacion complementaria:
% Controlador semiactivo con anti-windup del codigo 10 AW.
%
% Se mantienen fijas las matrices del controlador.
% No se realiza una nueva sintesis.
%
% Requiere:
% modelo_sae.mat
% controlador_hinf_sae.mat
% resultados_simulacion_sae_aw.mat

clear;
clc;
close all;

format short g;

%% 1. CARGAR MODELO Y CONTROLADORES

p0 = load('modelo_sae.mat');

k = load('controlador_hinf_sae.mat');

aw = load('resultados_simulacion_sae_aw.mat');

assert(p0.aprobado, ...
    'El modelo nominal no ha sido aprobado.');

assert(k.candidato, ...
    'El controlador ideal requiere revision.');

% Compensacion anti-windup verificada

k.Law = aw.Law;

k.Aaw = k.Ak-k.Law*k.Ck;

k.Baw = k.Bk-k.Law*k.Dk;

assert(all(real(eig(k.Aaw))<0), ...
    'La matriz interna compensada no es estable.');

%% 2. CONDICIONES DE EVALUACION

Ar = 0.002;

frecuencias = [1 2 4 6];

Tf = 150;

ventana = 10;

dt1 = 0.001;

dt2 = 0.0005;

% Limites de amortiguamiento propuestos

cmin = aw.cmin;

cmax = aw.cmax;

assert(cmin>0 && cmin<=p0.cw && p0.cw<=cmax);

% Ponderaciones y normalizacion originales

W = k.W;

wref = k.wref;

% Verificar coherencia con la evaluacion nominal

assert(isequal(frecuencias(:),aw.frecuencias(:)));

assert(Ar==aw.Ar && Tf==aw.Tf);

assert(ventana==aw.ventana);

%% 3. INCERTIDUMBRE PARAMETRICA

variacion = [-0.20 0 0.20];

msValores = p0.ms*(1+variacion);

musValores = p0.mus*(1+variacion);

nm = numel(variacion);

nc = nm^2;

nf = numel(frecuencias);

ntotal = nc*nf;

fprintf('\n========================================\n');
fprintf(' ROBUSTEZ PARAMETRICA FORMULA SAE\n');
fprintf('========================================\n');

fprintf('\nMasas suspendidas evaluadas (kg):\n');

disp(msValores);

fprintf('Masas no suspendidas evaluadas (kg):\n');

disp(musValores);

fprintf('Combinaciones de masas: %d\n',nc);

fprintf('Frecuencias por combinacion: %d\n',nf);

fprintf('Escenarios totales: %d\n',ntotal);

%% 4. CRITERIOS DE EVALUACION

% Se mantienen los criterios utilizados anteriormente.
% No representan especificaciones certificadas.

limMejora = -0.1;

limRecorrido = 1.10;

limCarga = 1.05;

limNumerico = 0.1;

limVentana = 0.5;

tolPotencia = 1e-8;

%% 5. RESERVAR RESULTADOS PARAMETRICOS

masaS = nan(nc,1);

masaUS = nan(nc,1);

poloDominante = nan(nc,1);

gammaIdeal = nan(nc,1);

gammaPasiva = nan(nc,1);

reduccionNorma = nan(nc,1);

estableIdeal = false(nc,1);

normaMenorUno = false(nc,1);

reduceNorma = false(nc,1);

mejoraMediaIdeal = nan(nc,1);

mejoraMediaSA = nan(nc,1);

mejoraMinIdeal = nan(nc,1);

mejoraMinSA = nan(nc,1);

relRecMaxIdeal = nan(nc,1);

relRecMaxSA = nan(nc,1);

relCargaMaxIdeal = nan(nc,1);

relCargaMaxSA = nan(nc,1);

FzminIdeal = nan(nc,1);

FzminSA = nan(nc,1);

ensayosIdeal = zeros(nc,1);

ensayosSA = zeros(nc,1);

completados = zeros(nc,1);

estado = strings(nc,1);

%% 6. RESERVAR RESULTADOS DE CADA ENSAYO

% Columnas de las matrices de resultados:
% 1 = suspension pasiva
% 2 = H infinito ideal
% 3 = H infinito semiactiva con anti-windup

casoEnsayo = zeros(ntotal,1);

freqEnsayo = zeros(ntotal,1);

rmsA = nan(ntotal,3);

recorrido = nan(ntotal,3);

rmsFz = nan(ntotal,3);

Fzmin = nan(ntotal,3);

mejora = nan(ntotal,2);

relRec = nan(ntotal,2);

relCarga = nan(ntotal,2);

errorNumerico = nan(ntotal,3);

errorNumericoInterno = nan(ntotal,1);

errorVentana = nan(ntotal,3);

errorInternoVentana = nan(ntotal,1);

fueraIntervalo = nan(ntotal,1);

fuerzaSolicitadaMax = nan(ntotal,1);

fuerzaAplicadaMax = nan(ntotal,1);

potenciaMin = nan(ntotal,1);

energia = nan(ntotal,1);

admisibleIdeal = false(ntotal,1);

admisibleSA = false(ntotal,1);

ensayoCompleto = false(ntotal,1);

mensaje = strings(ntotal,1);

%% 7. EVALUACION DE LAS COMBINACIONES

ic = 0;

nk = size(k.Ak,1);

for i = 1:nm

    for j = 1:nm

        ic = ic+1;

        fprintf('\n========================================\n');
        fprintf(' CASO PARAMETRICO %d DE %d\n',ic,nc);
        fprintf('========================================\n');

        %% 7.1 Actualizar solamente la planta

        p = p0;

        p.ms = msValores(i);

        p.mus = musValores(j);

        masaS(ic) = p.ms;

        masaUS(ic) = p.mus;

        fprintf('ms = %.4f kg\n',p.ms);

        fprintf('mus = %.4f kg\n',p.mus);

        % La rigidez y el amortiguamiento
        % permanecen constantes.

        a2 = [-p.kw/p.ms -p.cw/p.ms 0 p.cw/p.ms];

        a4 = [p.kw/p.mus p.cw/p.mus ...
            -p.kt/p.mus -p.cw/p.mus];

        p.Ap = [0 1 0 -1; a2; 0 0 0 1; a4];

        p.Bv = [0; -1/p.ms; 0; 1/p.mus];

        p.Ep = [0; 0; -1; 0];

        p.Cq = [a2; ...
            1 0 0 0; ...
            0 0 -p.kt 0; ...
            0 0 0 0];

        p.Dqv = [-1/p.ms; 0; 0; 1];

        % Carga estatica correspondiente
        % a la nueva combinacion de masas.

        p.Fz0 = (p.ms+p.mus)*p.g;

        filas = (ic-1)*nf+(1:nf);

        casoEnsayo(filas) = ic;

        freqEnsayo(filas) = frecuencias(:);

        %% 7.2 Reconstruir el lazo ideal

        % El controlador no se modifica.

        Acl = [p.Ap+p.Bv*k.Dk*p.Cy p.Bv*k.Ck; ...
            k.Bk*p.Cy k.Ak];

        polos = eig(Acl);

        poloDominante(ic) = max(real(polos));

        estableIdeal(ic) = all(real(polos)<0);

        fprintf('Polo dominante: %.10f\n', ...
            poloDominante(ic));

        fprintf('Estabilidad lineal: %d\n', ...
            estableIdeal(ic));

        if ~estableIdeal(ic)

            estado(ic) = "LAZO IDEAL INESTABLE";

            mensaje(filas) = "No evaluado temporalmente";

            fprintf('El lazo ideal es inestable.\n');

            continue;

        end

        %% 7.3 Verificar la norma H infinito

        % Se conservan las ponderaciones originales.

        Cz = W*p.Cq;

        Dzv = W*p.Dqv;

        Bcl = [p.Ep*wref; zeros(nk,1)];

        Ccl = [Cz+Dzv*k.Dk*p.Cy Dzv*k.Ck];

        Tcl = ss(Acl,Bcl,Ccl,zeros(4,1));

        Tpas = ss(p.Ap,p.Ep*wref,Cz,zeros(4,1));

        try

            gammaIdeal(ic) = hinfnorm(Tcl,1e-6);

            gammaPasiva(ic) = hinfnorm(Tpas,1e-6);

            assert(all(isfinite( ...
                [gammaIdeal(ic) gammaPasiva(ic)])), ...
                'Normas no finitas.');

        catch ME

            estado(ic) = "NORMA NO CONCLUYENTE";

            mensaje(filas) = string(ME.message);

            fprintf('%s\n',ME.message);

            continue;

        end

        reduccionNorma(ic) = 100*( ...
            1-gammaIdeal(ic)/gammaPasiva(ic));

        normaMenorUno(ic) = gammaIdeal(ic)<1;

        reduceNorma(ic) = gammaIdeal(ic)<gammaPasiva(ic);

        fprintf('Gamma pasiva: %.8f\n', ...
            gammaPasiva(ic));

        fprintf('Gamma ideal: %.8f\n', ...
            gammaIdeal(ic));

        fprintf('Reduccion de norma: %.6f %%\n', ...
            reduccionNorma(ic));

        %% 7.4 Evaluacion temporal

        for jf = 1:nf

            fila = filas(jf);

            fr = frecuencias(jf);

            fprintf('\nEvaluando %.1f Hz...\n',fr);

            try

                % Primera configuracion numerica

                R1 = simular_caso( ...
                    p,k,Acl,cmin,cmax, ...
                    Ar,fr,Tf,ventana, ...
                    dt1,1e-7,1e-9,60);

                % Configuracion refinada

                R2 = simular_caso( ...
                    p,k,Acl,cmin,cmax, ...
                    Ar,fr,Tf,ventana, ...
                    dt2,1e-9,1e-11,120);

                %% Guardar resultados refinados

                rmsA(fila,:) = R2.rmsA;

                recorrido(fila,:) = R2.recorrido;

                rmsFz(fila,:) = R2.rmsFz;

                Fzmin(fila,:) = R2.Fzmin;

                %% Reduccion de aceleracion

                mejora(fila,:) = 100*( ...
                    1-R2.rmsA(2:3)/R2.rmsA(1));

                %% Indicadores mecanicos relativos

                relRec(fila,:) = ...
                    R2.recorrido(2:3)/R2.recorrido(1);

                relCarga(fila,:) = ...
                    R2.rmsFz(2:3)/R2.rmsFz(1);

                %% Convergencia numerica

                errorNumerico(fila,:) = 100* ...
                    abs(R2.rmsA-R1.rmsA) ...
                    ./max(abs(R2.rmsA),1e-12);

                eInterno = 100* ...
                    abs(R2.rmsInterno-R1.rmsInterno) ...
                    ./max(abs(R2.rmsInterno),1e-9);

                errorNumericoInterno(fila) = ...
                    max(eInterno);

                %% Convergencia entre ventanas

                errorVentana(fila,:) = ...
                    R2.errorVentana;

                errorInternoVentana(fila) = ...
                    R2.errorInternoVentana;

                %% Fuerza y disipacion

                fueraIntervalo(fila) = R2.fuera;

                fuerzaSolicitadaMax(fila) = ...
                    R2.vsolMax;

                fuerzaAplicadaMax(fila) = ...
                    R2.vrealMax;

                potenciaMin(fila) = R2.potenciaMin;

                energia(fila) = R2.energia;

                %% Admisibilidad del sistema ideal

                admisibleIdeal(fila) = ...
                    estableIdeal(ic) ...
                    && mejora(fila,1)>=limMejora ...
                    && relRec(fila,1)<=limRecorrido ...
                    && relCarga(fila,1)<=limCarga ...
                    && all(R2.Fzmin([1 2])>0) ...
                    && max(errorNumerico(fila,[1 2])) ...
                        <limNumerico ...
                    && max(errorVentana(fila,[1 2])) ...
                        <=limVentana;

                %% Admisibilidad semiactiva

                admisibleSA(fila) = ...
                    mejora(fila,2)>=limMejora ...
                    && relRec(fila,2)<=limRecorrido ...
                    && relCarga(fila,2)<=limCarga ...
                    && all(R2.Fzmin([1 3])>0) ...
                    && max(errorNumerico(fila,[1 3])) ...
                        <limNumerico ...
                    && errorNumericoInterno(fila) ...
                        <limNumerico ...
                    && max(errorVentana(fila,[1 3])) ...
                        <=limVentana ...
                    && errorInternoVentana(fila) ...
                        <=limVentana ...
                    && potenciaMin(fila)>=-tolPotencia;

                ensayoCompleto(fila) = true;

                mensaje(fila) = "COMPLETADO";

                fprintf('Mejora ideal: %.6f %%\n', ...
                    mejora(fila,1));

                fprintf('Mejora semiactiva: %.6f %%\n', ...
                    mejora(fila,2));

                fprintf('Contacto ideal: %.6f N\n', ...
                    R2.Fzmin(2));

                fprintf('Contacto semiactivo: %.6f N\n', ...
                    R2.Fzmin(3));

                fprintf('Admisible ideal: %d\n', ...
                    admisibleIdeal(fila));

                fprintf('Admisible semiactiva: %d\n', ...
                    admisibleSA(fila));

            catch ME

                mensaje(fila) = string(ME.message);

                fprintf('\nEnsayo no concluyente:\n');

                fprintf('%s\n',getReport(ME, ...
                    'extended','hyperlinks','off'));

            end

        end

        %% 7.5 Resumen de la combinacion

        completados(ic) = sum(ensayoCompleto(filas));

        ensayosIdeal(ic) = sum(admisibleIdeal(filas));

        ensayosSA(ic) = sum(admisibleSA(filas));

        if all(ensayoCompleto(filas))

            mejoraMediaIdeal(ic) = ...
                mean(mejora(filas,1));

            mejoraMediaSA(ic) = ...
                mean(mejora(filas,2));

            mejoraMinIdeal(ic) = min(mejora(filas,1));

            mejoraMinSA(ic) = min(mejora(filas,2));

            relRecMaxIdeal(ic) = max(relRec(filas,1));

            relRecMaxSA(ic) = max(relRec(filas,2));

            relCargaMaxIdeal(ic) = ...
                max(relCarga(filas,1));

            relCargaMaxSA(ic) = ...
                max(relCarga(filas,2));

            FzminIdeal(ic) = min(Fzmin(filas,2));

            FzminSA(ic) = min(Fzmin(filas,3));

            estado(ic) = "COMPLETADO";

        else

            estado(ic) = "EVALUACION PARCIAL";

        end

        fprintf('\nEnsayos completados: %d/%d\n', ...
            completados(ic),nf);

        fprintf('Ensayos ideales admisibles: %d/%d\n', ...
            ensayosIdeal(ic),nf);

        fprintf('Ensayos semiactivos admisibles: %d/%d\n', ...
            ensayosSA(ic),nf);

    end

end

%% 8. TABLAS DE RESULTADOS PARAMETRICOS

Caso = (1:nc)';

T_lineal = table( ...
    Caso,masaS,masaUS, ...
    poloDominante,estableIdeal, ...
    gammaPasiva,gammaIdeal, ...
    reduccionNorma,normaMenorUno,reduceNorma, ...
    'VariableNames',{ ...
    'Caso','ms_kg','mus_kg', ...
    'PoloDominante','Estable', ...
    'GammaPasiva','GammaIdeal', ...
    'ReduccionNorma_pct','GammaMenorUno', ...
    'ReduceNorma'});

T_desempeno = table( ...
    Caso,masaS,masaUS, ...
    mejoraMediaIdeal,mejoraMediaSA, ...
    mejoraMinIdeal,mejoraMinSA, ...
    relRecMaxIdeal,relRecMaxSA, ...
    relCargaMaxIdeal,relCargaMaxSA, ...
    FzminIdeal,FzminSA, ...
    ensayosIdeal,ensayosSA, ...
    completados,estado, ...
    'VariableNames',{ ...
    'Caso','ms_kg','mus_kg', ...
    'MediaIdeal_pct','MediaSA_pct', ...
    'MinIdeal_pct','MinSA_pct', ...
    'RecMaxIdeal','RecMaxSA', ...
    'CargaMaxIdeal','CargaMaxSA', ...
    'FzminIdeal_N','FzminSA_N', ...
    'AdmisiblesIdeal','AdmisiblesSA', ...
    'Completados','Estado'});

%% 9. TABLA DETALLADA DE LOS 36 ESCENARIOS

T_ensayos = table( ...
    casoEnsayo,freqEnsayo, ...
    rmsA(:,1),rmsA(:,2),rmsA(:,3), ...
    mejora(:,1),mejora(:,2), ...
    relRec(:,1),relRec(:,2), ...
    relCarga(:,1),relCarga(:,2), ...
    Fzmin(:,1),Fzmin(:,2),Fzmin(:,3), ...
    fueraIntervalo, ...
    fuerzaSolicitadaMax,fuerzaAplicadaMax, ...
    admisibleIdeal,admisibleSA, ...
    ensayoCompleto,mensaje, ...
    'VariableNames',{ ...
    'Caso','Hz', ...
    'RMSPasiva','RMSIdeal','RMSSA', ...
    'MejoraIdeal_pct','MejoraSA_pct', ...
    'RelRecIdeal','RelRecSA', ...
    'RelCargaIdeal','RelCargaSA', ...
    'FzminPasiva_N','FzminIdeal_N','FzminSA_N', ...
    'Fuera_pct','SolicitadaMax_N','AplicadaMax_N', ...
    'AdmisibleIdeal','AdmisibleSA', ...
    'Completado','Estado'});

%% 10. COMPROBAR EL CASO NOMINAL

% El caso 5 debe reproducir los resultados
% del codigo 10 AW.

casoNominal = 5;

filasNominal = (casoNominal-1)*nf+(1:nf);

errorNominal = NaN;

fprintf('\n========================================\n');
fprintf(' VERIFICACION DEL CASO NOMINAL\n');
fprintf('========================================\n');

if all(ensayoCompleto(filasNominal))

    errNom = 100* ...
        abs(rmsA(filasNominal,:)-aw.rmsA) ...
        ./max(abs(aw.rmsA),1e-12);

    errorNominal = max(errNom(:));

    fprintf('Gamma nominal esperada: %.10f\n', ...
        k.gamma_cl);

    fprintf('Gamma nominal calculada: %.10f\n', ...
        gammaIdeal(casoNominal));

    fprintf('Error RMS respecto al codigo 10 AW: %.8f %%\n', ...
        errorNominal);

    if errorNominal<limNumerico

        fprintf('Reproduccion nominal: COHERENTE\n');

    else

        fprintf('Reproduccion nominal: REQUIERE REVISION\n');

    end

    disp(T_ensayos(filasNominal,:));

else

    fprintf('Caso nominal incompleto.\n');

end

%% 11. PRESENTACION DE RESULTADOS

fprintf('\n========================================\n');
fprintf(' RESULTADOS DE ROBUSTEZ LINEAL\n');
fprintf('========================================\n');

disp(T_lineal);

fprintf('\nDESEMPENO PARAMETRICO\n');

disp(T_desempeno);

fprintf('\n========================================\n');
fprintf(' RESUMEN GENERAL\n');
fprintf('========================================\n');

fprintf('Combinaciones lineales estables: %d/%d\n', ...
    sum(estableIdeal),nc);

fprintf('Combinaciones con norma inferior a uno: %d/%d\n', ...
    sum(normaMenorUno),nc);

fprintf('Combinaciones que reducen la norma: %d/%d\n', ...
    sum(reduceNorma),nc);

fprintf('Escenarios temporales completos: %d/%d\n', ...
    sum(ensayoCompleto),ntotal);

fprintf('Ensayos ideales admisibles: %d/%d\n', ...
    sum(admisibleIdeal),ntotal);

fprintf('Ensayos semiactivos admisibles: %d/%d\n', ...
    sum(admisibleSA),ntotal);

fprintf('Combinaciones totalmente admisibles ideal: %d/%d\n', ...
    sum(ensayosIdeal==nf),nc);

fprintf('Combinaciones totalmente admisibles SA: %d/%d\n', ...
    sum(ensayosSA==nf),nc);

validosGamma = isfinite(gammaIdeal);

if any(validosGamma)

    fprintf('Mayor norma H infinito ideal: %.8f\n', ...
        max(gammaIdeal(validosGamma)));

    fprintf('Menor reduccion de norma: %.6f %%\n', ...
        min(reduccionNorma(validosGamma)));

end

fprintf('Mayor parte real de polos evaluados: %.10f\n', ...
    max(poloDominante));

validos = ensayoCompleto;

if any(validos)

    MI = mejora(validos,1);

    MS = mejora(validos,2);

    fprintf('Mejora media ideal global: %.6f %%\n', ...
        mean(MI));

    fprintf('Mejora minima ideal: %.6f %%\n', ...
        min(MI));

    fprintf('Mejora maxima ideal: %.6f %%\n', ...
        max(MI));

    fprintf('Mejora media semiactiva global: %.6f %%\n', ...
        mean(MS));

    fprintf('Mejora minima semiactiva: %.6f %%\n', ...
        min(MS));

    fprintf('Mejora maxima semiactiva: %.6f %%\n', ...
        max(MS));

    fprintf('Menor carga vertical ideal: %.6f N\n', ...
        min(Fzmin(validos,2)));

    fprintf('Menor carga vertical semiactiva: %.6f N\n', ...
        min(Fzmin(validos,3)));

    E = errorNumerico(validos,:);

    fprintf('Mayor error numerico de aceleracion: %.8f %%\n', ...
        max(E(:)));

    fprintf('Mayor error numerico interno: %.8f %%\n', ...
        max(errorNumericoInterno(validos)));

end

%% 12. GUARDAR RESULTADOS

save('resultados_robustez_sae.mat', ...
    'T_lineal','T_desempeno','T_ensayos', ...
    'msValores','musValores','variacion', ...
    'frecuencias','Ar','Tf','ventana', ...
    'dt1','dt2','cmin','cmax', ...
    'W','wref','k', ...
    'poloDominante','gammaPasiva','gammaIdeal', ...
    'reduccionNorma','estableIdeal', ...
    'normaMenorUno','reduceNorma', ...
    'rmsA','recorrido','rmsFz','Fzmin', ...
    'mejora','relRec','relCarga', ...
    'errorNumerico','errorNumericoInterno', ...
    'errorVentana','errorInternoVentana', ...
    'fueraIntervalo','fuerzaSolicitadaMax', ...
    'fuerzaAplicadaMax','potenciaMin','energia', ...
    'admisibleIdeal','admisibleSA', ...
    'ensayoCompleto','errorNominal', ...
    'limMejora','limRecorrido','limCarga', ...
    'limNumerico','limVentana','tolPotencia');

%% 13. GRAFICAS DE SENSIBILIDAD PARAMETRICA

% Filas: masa suspendida
% Columnas: masa no suspendida

M_gamma = reshape(gammaIdeal,nm,nm)';

M_ideal = reshape(mejoraMediaIdeal,nm,nm)';

M_sa = reshape(mejoraMediaSA,nm,nm)';

figure('Color','w', ...
    'Position',[100 100 1400 450]);

tiledlayout(1,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

nexttile;

mapa_resultados(M_gamma, ...
    msValores,musValores, ...
    'Norma H infinito ideal','%.4f');

nexttile;

mapa_resultados(M_ideal, ...
    msValores,musValores, ...
    'Mejora media ideal (%)','%.2f');

nexttile;

mapa_resultados(M_sa, ...
    msValores,musValores, ...
    'Mejora media semiactiva (%)','%.2f');

sgtitle('Sensibilidad parametrica - Formula SAE');

exportgraphics(gcf, ...
    'robustez_masas_sae.png', ...
    'Resolution',300);

fprintf('\n========================================\n');
fprintf(' ARCHIVOS GENERADOS\n');
fprintf('========================================\n');

fprintf('resultados_robustez_sae.mat\n');

fprintf('robustez_masas_sae.png\n');

fprintf('\nEvaluacion finalizada.\n');

fprintf(['La evaluacion corresponde a un conjunto ', ...
    'discreto de incertidumbres.\n']);

fprintf(['No constituye una demostracion formal ', ...
    'de robustez global.\n']);

%% =========================================
% FUNCIONES LOCALES
% =========================================

function R = simular_caso( ...
    p,k,Acl,cmin,cmax, ...
    Ar,fr,Tf,ventana, ...
    dt,rtol,atol,nstep)

    nk = size(k.Ak,1);

    N = round(Tf/dt);

    t = (0:N)'*dt;

    omega = 2*pi*fr;

    w = Ar*omega*cos(omega*t);

    %% 1. Suspension pasiva

    Gpas = ss(p.Ap,p.Ep, ...
        eye(4),zeros(4,1));

    Xpas = lsim(Gpas,w,t);

    %% 2. Control H infinito ideal

    Bideal = [p.Ep; zeros(nk,1)];

    Gideal = ss(Acl,Bideal, ...
        eye(4+nk),zeros(4+nk,1));

    Xideal = lsim(Gideal,w,t);

    Yideal = Xideal(:,1:4)*p.Cy';

    videal = Xideal(:,5:end)*k.Ck' ...
        +Yideal*k.Dk';

    %% 3. Control semiactivo con anti-windup

    opciones = odeset( ...
        'RelTol',rtol, ...
        'AbsTol',atol, ...
        'MaxStep',1/(nstep*fr));

    X0 = zeros(4+nk,1);

    [ts,Xsa] = ode15s( ...
        @(tt,xx) dinamica_sa(tt,xx,p,k, ...
        cmin,cmax,Ar,omega), ...
        t,X0,opciones);

    assert(numel(ts)==numel(t), ...
        'Integracion semiactiva incompleta.');

    assert(all(isfinite(Xpas(:))) ...
        && all(isfinite(Xideal(:))) ...
        && all(isfinite(Xsa(:))), ...
        'Estados no finitos.');

    %% 4. Fuerza semiactiva

    Xcontrol = Xsa(:,5:end);

    Ysa = Xsa(:,1:4)*p.Cy';

    vsol = Xcontrol*k.Ck'+Ysa*k.Dk';

    vel = Xsa(:,2)-Xsa(:,4);

    v1 = (cmin-p.cw)*vel;

    v2 = (cmax-p.cw)*vel;

    vmin = min(v1,v2);

    vmax = max(v1,v2);

    vreal = min(vmax,max(vmin,vsol));

    assert(all(isfinite(vsol)) ...
        && all(isfinite(vreal)), ...
        'Fuerzas no finitas.');

    %% 5. Variables fisicas

    Qpas = Xpas*p.Cq';

    Qideal = Xideal(:,1:4)*p.Cq' ...
        +videal*p.Dqv';

    Qsa = Xsa(:,1:4)*p.Cq' ...
        +vreal*p.Dqv';

    a = [Qpas(:,1) Qideal(:,1) Qsa(:,1)];

    zdef = [Qpas(:,2) Qideal(:,2) Qsa(:,2)];

    deltaFz = [Qpas(:,3) Qideal(:,3) Qsa(:,3)];

    Fz = p.Fz0+deltaFz;

    %% 6. Ventanas de evaluacion

    Nv = round(ventana/dt);

    Nt = numel(t);

    idx = (Nt-Nv):(Nt-1);

    idxPrev = (Nt-2*Nv):(Nt-Nv-1);

    %% 7. Indicadores mecanicos

    R.rmsA = sqrt(mean(a(idx,:).^2,1));

    R.recorrido = max(abs(zdef),[],1);

    R.rmsFz = sqrt(mean(deltaFz(idx,:).^2,1));

    R.Fzmin = min(Fz,[],1);

    %% 8. Convergencia de aceleracion

    rmsPrev = sqrt(mean(a(idxPrev,:).^2,1));

    R.errorVentana = 100* ...
        abs(R.rmsA-rmsPrev) ...
        ./max(abs(R.rmsA),1e-12);

    %% 9. Convergencia interna

    rmsX = vecnorm(Xcontrol(idx,:),2,1) ...
        /sqrt(Nv);

    rmsXprev = vecnorm(Xcontrol(idxPrev,:),2,1) ...
        /sqrt(Nv);

    rmsV = norm(vsol(idx))/sqrt(Nv);

    rmsVprev = norm(vsol(idxPrev))/sqrt(Nv);

    R.rmsInterno = [rmsX rmsV];

    rmsInternoPrev = [rmsXprev rmsVprev];

    R.errorInternoVentana = max(100* ...
        abs(R.rmsInterno-rmsInternoPrev) ...
        ./max(abs(R.rmsInterno),1e-9));

    %% 10. Factibilidad de fuerza

    epsF = 1e-6;

    fuera = vsol<vmin-epsF ...
        | vsol>vmax+epsF;

    R.fuera = 100*mean(fuera(idx));

    R.vsolMax = max(abs(vsol(idx)));

    R.vrealMax = max(abs(vreal(idx)));

    %% 11. Disipacion

    potencia = (p.cw*vel+vreal).*vel;

    R.potenciaMin = min(potencia);

    idxE = (Nt-Nv):Nt;

    R.energia = trapz(t(idxE),potencia(idxE));

    %% 12. Verificar indicadores finitos

    indicadores = [ ...
        R.rmsA R.recorrido R.rmsFz R.Fzmin ...
        R.errorVentana R.rmsInterno ...
        R.errorInternoVentana ...
        R.vsolMax R.vrealMax ...
        R.potenciaMin R.energia];

    assert(all(isfinite(indicadores)), ...
        'Indicadores de desempeno no finitos.');

end

%% =========================================
% DINAMICA SEMIACTIVA COMPENSADA
% =========================================

function dX = dinamica_sa( ...
    t,X,p,k,cmin,cmax,Ar,omega)

    x = X(1:4);

    xk = X(5:end);

    y = p.Cy*x;

    v = k.Ck*xk+k.Dk*y;

    vel = x(2)-x(4);

    v1 = (cmin-p.cw)*vel;

    v2 = (cmax-p.cw)*vel;

    vmin = min(v1,v2);

    vmax = max(v1,v2);

    vreal = min(vmax,max(vmin,v));

    w = Ar*omega*cos(omega*t);

    dx = p.Ap*x+p.Bv*vreal+p.Ep*w;

    dxk = k.Aaw*xk+k.Baw*y+k.Law*vreal;

    dX = [dx; dxk];

end

%% =========================================
% MAPAS DE SENSIBILIDAD
% =========================================

function mapa_resultados(M,ms,mus,titulo,formato)

    h = imagesc(M);

    set(h,'AlphaData',isfinite(M));

    set(gca,'YDir','normal');

    set(gca,'Color',[0.9 0.9 0.9]);

    colorbar;

    xticks(1:numel(mus));

    yticks(1:numel(ms));

    xticklabels(compose('%.2f',mus));

    yticklabels(compose('%.2f',ms));

    xlabel('Masa no suspendida (kg)');

    ylabel('Masa suspendida (kg)');

    title(titulo);

    axis square;

    for i = 1:size(M,1)

        for j = 1:size(M,2)

            if isfinite(M(i,j))

                etiqueta = sprintf(formato,M(i,j));

            else

                etiqueta = 'N/D';

            end

            text(j,i,etiqueta, ...
                'HorizontalAlignment','center', ...
                'FontWeight','bold', ...
                'Color','k', ...
                'BackgroundColor','w');

        end

    end

end
