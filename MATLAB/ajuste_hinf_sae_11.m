
%% AJUSTE DE PONDERACIONES H INFINITO - FORMULA SAE
% UPS Racing Team - Suspension delantera
%
% Evaluacion de controladores H infinito con
% compensacion anti-windup y amortiguamiento variable.
%
% Requiere:
% modelo_sae.mat
% controlador_hinf_sae.mat
% resultados_simulacion_sae_aw.mat
%
% Busqueda exploratoria, no optimizacion global.

clear;
clc;
close all;

format short g;

%% 1. CARGAR MODELO Y RESULTADOS ANTERIORES

p = load('modelo_sae.mat');

k0 = load('controlador_hinf_sae.mat');

base = load('resultados_simulacion_sae_aw.mat');

assert(p.aprobado && k0.candidato, ...
    'Revisar los resultados de los codigos 08 y 09.');

%% 2. CONDICIONES DE EVALUACION

Ar = 0.002;

frecuencias = [1 2 4 6];

Tf = 150;

ventana = 10;

dt1 = 0.001;

dt2 = 0.0005;

cmin = min(p.ccomp,p.cext)/p.MR^2;

cmax = max(p.ccomp,p.cext)/p.MR^2;

wref = k0.wref;

Wcomun = k0.W;

assert(isequal(base.frecuencias(:),frecuencias(:)));

assert(base.Ar == Ar && base.Tf == Tf);

assert(base.ventana == ventana);

assert(abs(base.cmin-cmin)<1e-8);

assert(abs(base.cmax-cmax)<1e-8);

%% 3. CRITERIOS DE ADMISIBILIDAD

limMejora = -0.1;

limRecorrido = 1.10;

limCarga = 1.05;

limNumerico = 0.1;

limVentana = 0.5;

tolPotencia = 1e-8;

%% 4. COMBINACIONES DE PONDERACIONES

% Columnas:
% Multiplicador Ws
% Multiplicador Wv

factores = [
    1     10;
    1    100;
    5      1;
    5     10;
    10    10;
    10   100
];

nc = size(factores,1);

nf = numel(frecuencias);

fprintf('\n========================================\n');
fprintf(' AJUSTE DE PONDERACIONES FORMULA SAE\n');
fprintf('========================================\n');

fprintf('Combinaciones nuevas: %d\n',nc);

fprintf('Frecuencias por combinacion: %d\n',nf);

fprintf('Amortiguamiento minimo: %.6f Ns/m\n',cmin);

fprintf('Amortiguamiento maximo: %.6f Ns/m\n',cmax);

%% 5. SUSPENSION PASIVA DE REFERENCIA

% Se calcula una sola vez para cada configuracion
% numerica y se reutiliza para todos los candidatos.

fprintf('\nCalculando suspension pasiva...\n');

P1 = calcular_pasiva(p,frecuencias, ...
    Ar,Tf,ventana,dt1);

P2 = calcular_pasiva(p,frecuencias, ...
    Ar,Tf,ventana,dt2);

%% 6. RESERVAR RESULTADOS

Ws_resultado = nan(nc,1);

Wv_resultado = nan(nc,1);

gamma_prop = nan(nc,1);

gamma_comun = nan(nc,1);

poloCL = nan(nc,1);

poloK = nan(nc,1);

poloAW = nan(nc,1);

mejoraMedia = nan(nc,1);

mejoraMinima = nan(nc,1);

relRecMax = nan(nc,1);

relCargaMax = nan(nc,1);

Fzmin = nan(nc,1);

fueraMedia = nan(nc,1);

errorNumMax = nan(nc,1);

errorVentMax = nan(nc,1);

ensayos = zeros(nc,1);

verificado = false(nc,1);

admisible = false(nc,1);

estado = strings(nc,1);

detalle = cell(nc,1);

controladores = cell(nc,1);

%% 7. EVALUACION DE CANDIDATOS

for ic = 1:nc

    fprintf('\n========================================\n');
    fprintf(' CASO %d DE %d\n',ic,nc);
    fprintf('========================================\n');

    try

        %% 7.1 Ponderaciones

        Wa = k0.Wa;

        Ws = k0.Ws*factores(ic,1);

        Wt = k0.Wt;

        Wv = k0.Wv*factores(ic,2);

        W = diag([Wa Ws Wt Wv]);

        Ws_resultado(ic) = Ws;

        Wv_resultado(ic) = Wv;

        fprintf('Wa = %.8f\n',Wa);
        fprintf('Ws = %.8f\n',Ws);
        fprintf('Wt = %.8f\n',Wt);
        fprintf('Wv = %.8f\n',Wv);

        %% 7.2 Nueva sintesis H infinito

        k = sintetizar_controlador(p,W, ...
            Wcomun,wref);

        gamma_prop(ic) = k.gamma_propia;

        gamma_comun(ic) = k.gamma_comun;

        poloCL(ic) = max(real(eig(k.Acl)));

        poloK(ic) = max(real(eig(k.Ak)));

        fprintf('Gamma con ponderaciones propias: %.8f\n', ...
            gamma_prop(ic));

        fprintf('Gamma con ponderaciones comunes: %.8f\n', ...
            gamma_comun(ic));

        fprintf('Polo dominante del lazo ideal: %.8f\n', ...
            poloCL(ic));

        fprintf('Polo dominante del controlador: %.8f\n', ...
            poloK(ic));

        %% 7.3 Compensacion anti-windup

        k = compensar_controlador(k);

        poloAW(ic) = max(real(eig(k.Aaw)));

        fprintf('Polo dominante compensado: %.8f\n', ...
            poloAW(ic));

        %% 7.4 Evaluacion preliminar

       clear R1;

        for j = 1:nf

            R1(j) = simular_semiactiva( ...
                p,k,P1(j),cmin,cmax, ...
                Ar,frecuencias(j),Tf,ventana, ...
                dt1,1e-7,1e-9,60);

            R1(j).cumple = evaluar_criterios( ...
                R1(j),limMejora,limRecorrido, ...
                limCarga,limVentana,tolPotencia);

            fprintf(['%.0f Hz | Mejora = %8.4f %%', ...
                ' | Recorrido = %.5f', ...
                ' | Cumple = %d\n'], ...
                frecuencias(j), ...
                R1(j).mejora, ...
                R1(j).relRec, ...
                R1(j).cumple);

        end

        R = R1;

        detalle{ic} = R1;

        controladores{ic} = k;

        %% 7.5 Refinamiento numerico

        if all([R1.cumple])

            fprintf('\nEvaluacion preliminar superada.\n');

            fprintf('Realizando verificacion refinada...\n');

            clear R2;

            for j = 1:nf

                R2(j) = simular_semiactiva( ...
                    p,k,P2(j),cmin,cmax, ...
                    Ar,frecuencias(j),Tf,ventana, ...
                    dt2,1e-9,1e-11,120);

                % Comparacion de aceleracion RMS

                eA = 100*abs( ...
                    R2(j).rmsA-R1(j).rmsA) ...
                    ./max(abs(R2(j).rmsA),1e-12);

                % Comparacion de estados internos
                % y fuerza solicitada

                eX = 100*abs( ...
                    R2(j).rmsInterno-R1(j).rmsInterno) ...
                    ./max(abs(R2(j).rmsInterno),1e-9);

                R2(j).errorNum = max([eA eX]);

                cumpleFisico = evaluar_criterios( ...
                    R2(j),limMejora,limRecorrido, ...
                    limCarga,limVentana,tolPotencia);

                R2(j).cumple = cumpleFisico ...
                    && R2(j).errorNum<limNumerico;

                fprintf(['%.0f Hz | Error numerico = ', ...
                    '%.8f %% | Cumple = %d\n'], ...
                    frecuencias(j), ...
                    R2(j).errorNum, ...
                    R2(j).cumple);

            end

            R = R2;

            detalle{ic} = R2;

            verificado(ic) = true;

            errorNumMax(ic) = max([R2.errorNum]);

            admisible(ic) = all([R2.cumple]);

            if admisible(ic)

                estado(ic) = "ADMISIBLE";

            else

                estado(ic) = "NO ADMISIBLE REFINADO";

            end

        else

            estado(ic) = "NO SUPERA PRELIMINAR";

        end

        %% 7.6 Resumen del candidato

        mejoraMedia(ic) = mean([R.mejora]);

        mejoraMinima(ic) = min([R.mejora]);

        relRecMax(ic) = max([R.relRec]);

        relCargaMax(ic) = max([R.relCarga]);

        Fzmin(ic) = min([R.Fzmin]);

        fueraMedia(ic) = mean([R.fuera]);

        errorVentMax(ic) = max([R.errorVentana]);

        ensayos(ic) = sum([R.cumple]);

        fprintf('\nMejora media: %.6f %%\n', ...
            mejoraMedia(ic));

        fprintf('Mejora minima: %.6f %%\n', ...
            mejoraMinima(ic));

        fprintf('Mayor relacion de recorrido: %.6f\n', ...
            relRecMax(ic));

        fprintf('Mayor relacion de carga: %.6f\n', ...
            relCargaMax(ic));

        fprintf('Ensayos que cumplen: %d/%d\n', ...
            ensayos(ic),nf);

        fprintf('Estado: %s\n',char(estado(ic)));

    catch ME

    estado(ic) = "NO CONCLUYENTE";

    admisible(ic) = false;

    fprintf('\nCaso no concluyente:\n');

    fprintf('%s\n',ME.message);

    fprintf('\nDETALLE DEL ERROR:\n');

    fprintf('%s\n',getReport(ME,'extended', ...
        'hyperlinks','off'));

end

end

%% 8. TABLA GENERAL DE RESULTADOS

Caso = (1:nc)';

T_ajuste = table( ...
    Caso, ...
    Ws_resultado, ...
    Wv_resultado, ...
    gamma_prop, ...
    gamma_comun, ...
    mejoraMedia, ...
    mejoraMinima, ...
    relRecMax, ...
    relCargaMax, ...
    Fzmin, ...
    fueraMedia, ...
    ensayos, ...
    verificado, ...
    estado, ...
    'VariableNames',{ ...
    'Caso', ...
    'Ws', ...
    'Wv', ...
    'GammaPropia', ...
    'GammaComun', ...
    'MejoraMedia_pct', ...
    'MejoraMin_pct', ...
    'RelacionRecMax', ...
    'RelacionCargaMax', ...
    'Fzmin_N', ...
    'FueraMedia_pct', ...
    'EnsayosCumplen', ...
    'Refinado', ...
    'Estado'});

T_verificacion = table( ...
    Caso, ...
    poloCL, ...
    poloK, ...
    poloAW, ...
    errorNumMax, ...
    errorVentMax, ...
    admisible, ...
    'VariableNames',{ ...
    'Caso', ...
    'PoloCL', ...
    'PoloControlador', ...
    'PoloAW', ...
    'ErrorNumerico_pct', ...
    'ErrorVentana_pct', ...
    'Admisible'});

fprintf('\n========================================\n');
fprintf(' RESULTADOS GENERALES DEL AJUSTE\n');
fprintf('========================================\n');

disp(T_ajuste);

fprintf('\nVERIFICACION DE CANDIDATOS\n');

disp(T_verificacion);

%% 9. REFERENCIA ORIGINAL CON ANTI-WINDUP

fprintf('\n========================================\n');
fprintf(' REFERENCIA ORIGINAL CON ANTI-WINDUP\n');
fprintf('========================================\n');

fprintf('Mejora media original: %.6f %%\n', ...
    mean(base.mejora(:,2)));

fprintf('Mejora minima original: %.6f %%\n', ...
    min(base.mejora(:,2)));

fprintf('Gamma original: %.8f\n',k0.gamma_cl);

fprintf('Ensayos admisibles originales: %d/%d\n', ...
    sum(base.admisible),nf);

fprintf('\nNorma pasiva con ponderaciones comunes: %.8f\n', ...
    k0.gamma_pas);

%% 10. SELECCION DEL CONTROLADOR

validos = find(admisible);

seleccionado = [];

casoSeleccionado = NaN;

T_seleccionado = table();

fprintf('\n========================================\n');
fprintf(' SELECCION DEL CONTROLADOR\n');
fprintf('========================================\n');

if isempty(validos)

    fprintf('No se obtuvo un candidato admisible.\n');

    fprintf('No procede la evaluacion final de robustez.\n');

    fprintf('Los resultados preliminares se conservan.\n');

else

    % Mayor mejora media entre casos admisibles.
    % No implica optimalidad global.

    [~,pos] = max(mejoraMedia(validos));

    casoSeleccionado = validos(pos);

    seleccionado = controladores{casoSeleccionado};

    seleccionado.caso = casoSeleccionado;

    seleccionado.cmin = cmin;

    seleccionado.cmax = cmax;

    seleccionado.resultados = detalle{casoSeleccionado};

    R = seleccionado.resultados;

    fprintf('Caso seleccionado: %d\n', ...
        casoSeleccionado);

    fprintf('Mejora media: %.6f %%\n', ...
        mejoraMedia(casoSeleccionado));

    fprintf('Mejora minima: %.6f %%\n', ...
        mejoraMinima(casoSeleccionado));

    fprintf('Gamma comun: %.8f\n', ...
        gamma_comun(casoSeleccionado));

    fprintf('Ensayos admisibles: %d/%d\n',nf,nf);

    %% Tabla detallada del candidato seleccionado

    RA = vertcat(R.rmsA);

    T_seleccionado = table( ...
        frecuencias(:), ...
        RA(:,1), ...
        RA(:,2), ...
        [R.mejora]', ...
        1000*[R.recPas]', ...
        1000*[R.recSA]', ...
        [R.relCarga]', ...
        [R.Fzmin]', ...
        [R.vsolMax]', ...
        [R.vrealMax]', ...
        [R.fuera]', ...
        [R.errorNum]', ...
        [R.errorVentana]', ...
        'VariableNames',{ ...
        'Hz', ...
        'RMS_Pasiva', ...
        'RMS_Semiactiva', ...
        'Mejora_pct', ...
        'RecPasiva_mm', ...
        'RecSemiactiva_mm', ...
        'RelacionCargaRMS', ...
        'Fzmin_N', ...
        'SolicitadaMax_N', ...
        'AplicadaMax_N', ...
        'Fuera_pct', ...
        'ErrorNumerico_pct', ...
        'ErrorVentana_pct'});

    fprintf('\nRESULTADOS DEL CANDIDATO SELECCIONADO\n');

    disp(T_seleccionado);

    fprintf('\nCandidato disponible para robustez.\n');

end

%% 11. GRAFICA COMPARATIVA DEL AJUSTE

figure('Color','w', ...
    'Position',[100 100 1200 650]);

hold on;

% Referencia original

bar(0,mean(base.mejora(:,2)), ...
    'FaceColor',[0.45 0.45 0.45]);

% Solo se representan casos con resultados completos

for ic = 1:nc

    if ~isfinite(mejoraMedia(ic))

        continue;

    end

    if admisible(ic)

        color = [0.15 0.50 0.25];

    else

        color = [0.75 0.30 0.20];

    end

    bar(ic,mejoraMedia(ic), ...
        'FaceColor',color);

end

% Elementos auxiliares para la leyenda

h0 = plot(nan,nan,'s', ...
    'MarkerFaceColor',[0.45 0.45 0.45], ...
    'MarkerEdgeColor','none');

h1 = plot(nan,nan,'s', ...
    'MarkerFaceColor',[0.15 0.50 0.25], ...
    'MarkerEdgeColor','none');

h2 = plot(nan,nan,'s', ...
    'MarkerFaceColor',[0.75 0.30 0.20], ...
    'MarkerEdgeColor','none');

yline(0,'--k','HandleVisibility','off');

grid on;

xticks(0:nc);
xlim([-0.5 nc+0.5]);
xticklabels({'Original AW','Caso 1', ...
    'Caso 2','Caso 3','Caso 4', ...
    'Caso 5','Caso 6'});

ylabel('Reduccion media de aceleracion RMS (%)');

xlabel('Combinacion de ponderaciones');

title('Ajuste del controlador semiactivo - Formula SAE');

legend([h0 h1 h2], ...
    {'Referencia original', ...
    'Admisible verificado', ...
    'No supera evaluacion'}, ...
    'Location','best');

exportgraphics(gcf, ...
    'ajuste_ponderaciones_sae.png', ...
    'Resolution',300);

%% 12. GUARDAR RESULTADOS

save('resultados_ajuste_sae.mat', ...
    'T_ajuste', ...
    'T_verificacion', ...
    'T_seleccionado', ...
    'factores', ...
    'controladores', ...
    'detalle', ...
    'seleccionado', ...
    'casoSeleccionado', ...
    'admisible', ...
    'verificado', ...
    'frecuencias', ...
    'Ar', ...
    'Tf', ...
    'ventana', ...
    'dt1', ...
    'dt2', ...
    'cmin', ...
    'cmax', ...
    'Wcomun', ...
    'wref', ...
    'limMejora', ...
    'limRecorrido', ...
    'limCarga', ...
    'limNumerico', ...
    'limVentana', ...
    'tolPotencia');

fprintf('\n========================================\n');
fprintf(' ARCHIVOS GENERADOS\n');
fprintf('========================================\n');

fprintf('resultados_ajuste_sae.mat\n');

fprintf('ajuste_ponderaciones_sae.png\n');

fprintf('\nEvaluacion finalizada.\n');

%% =========================================
% FUNCIONES LOCALES
% =========================================

function k = sintetizar_controlador(p,W, ...
    Wcomun,wref)

    %% Planta generalizada

    Cz = W*p.Cq;

    Dzv = W*p.Dqv;

    Bgen = [p.Ep*wref p.Bv];

    Cgen = [Cz; p.Cy];

    Dgen = [zeros(4,1) Dzv; zeros(2,2)];

    Pd = ss(p.Ap,Bgen,Cgen,Dgen);

    %% Sintesis

    [K,CL,gamma] = hinfsyn(Pd,2,1);

    assert(~isempty(K) && isfinite(gamma), ...
        'Sintesis H infinito no valida.');

    [Ak,Bk,Ck,Dk] = ssdata(K);

    nk = size(Ak,1);

    %% Interconexion original

    Acl = [p.Ap+p.Bv*Dk*p.Cy p.Bv*Ck; ...
        Bk*p.Cy Ak];

    assert(all(real(eig(Acl))<0), ...
        'Lazo cerrado ideal inestable.');

    Bcl = [p.Ep*wref; zeros(nk,1)];

    Ccl = [Cz+Dzv*Dk*p.Cy Dzv*Ck];

    Tcl = ss(Acl,Bcl,Ccl,zeros(4,1));

    %% Norma con ponderaciones propias

    gamma_propia = hinfnorm(Tcl,1e-6);

    gamma_CL = hinfnorm(CL,1e-6);

    assert(isfinite(gamma_propia) ...
        && isfinite(gamma_CL), ...
        'Norma no finita.');

    errorCL = 100*abs(gamma_CL-gamma_propia) ...
        /max(gamma_propia,1e-12);

    assert(errorCL<=0.1, ...
        'Inconsistencia entre las interconexiones.');

    Tpas = ss(p.Ap,p.Ep*wref,Cz,zeros(4,1));

    gamma_pas_propia = hinfnorm(Tpas,1e-6);

    assert(gamma_propia<gamma_pas_propia, ...
        'La sintesis no reduce su norma ponderada.');

    %% Norma con ponderaciones comunes

    % Se conserva la misma escala de desempeno
    % para todos los candidatos.

    Czc = Wcomun*p.Cq;

    Dzvc = Wcomun*p.Dqv;

    Cclc = [Czc+Dzvc*Dk*p.Cy Dzvc*Ck];

    Tclc = ss(Acl,Bcl,Cclc,zeros(4,1));

    gamma_comun = hinfnorm(Tclc,1e-6);

    assert(isfinite(gamma_comun), ...
        'Norma comun no finita.');

    %% Guardar controlador

    k.K = K;

    k.Ak = Ak;

    k.Bk = Bk;

    k.Ck = Ck;

    k.Dk = Dk;

    k.Acl = Acl;

    k.W = W;

    k.gamma_propia = gamma_propia;

    k.gamma_pas_propia = gamma_pas_propia;

    k.gamma_comun = gamma_comun;

    k.gamma_hinfsyn = gamma;

end

%% =========================================
% COMPENSACION ANTI-WINDUP
% =========================================

function k = compensar_controlador(k)

    [V,Lambda] = eig(k.Ak);

    lambda = diag(Lambda);

    iu = find(real(lambda)>=0);

    nk = size(k.Ak,1);

    if isempty(iu)

        % No se requiere desplazar modos inestables

        Law = zeros(nk,1);

    else

        % Se conserva el metodo utilizado en el
        % codigo 10 AW: desplazar un polo real positivo.

        assert(numel(iu)==1, ...
            'El metodo requiere un unico polo inestable.');

        assert(abs(imag(lambda(iu)))<1e-8, ...
            'El polo inestable debe ser real.');

        lambda_u = real(lambda(iu));

        assert(lambda_u>0, ...
            'El metodo requiere un polo positivo.');

        lambda_obj = -lambda_u;

        r = real(V(:,iu));

        r = r/norm(r);

        ganancia_modo = k.Ck*r;

        assert(abs(ganancia_modo)> ...
            1e-10*norm(k.Ck)*norm(r), ...
            'Modo inestable no compensable.');

        Law = (lambda_u-lambda_obj)*r ...
            /ganancia_modo;

    end

    k.Law = Law;

    k.Aaw = k.Ak-Law*k.Ck;

    k.Baw = k.Bk-Law*k.Dk;

    assert(all(real(eig(k.Aaw))<0), ...
        'Matriz interna compensada inestable.');

end

%% =========================================
% CALCULO DE LA SUSPENSION PASIVA
% =========================================

function P = calcular_pasiva(p,frecuencias, ...
    Ar,Tf,ventana,dt)

    N = round(Tf/dt);

    t = (0:N)'*dt;

    Nv = round(ventana/dt);

    Nt = numel(t);

    idx = (Nt-Nv):(Nt-1);

    idxPrev = (Nt-2*Nv):(Nt-Nv-1);

    Gpas = ss(p.Ap,p.Ep,eye(4),zeros(4,1));

    for j = 1:numel(frecuencias)

        omega = 2*pi*frecuencias(j);

        w = Ar*omega*cos(omega*t);

        Xpas = lsim(Gpas,w,t);

        Qpas = Xpas*p.Cq';

        a = Qpas(:,1);

        zdef = Qpas(:,2);

        deltaFz = Qpas(:,3);

        Fz = p.Fz0+deltaFz;

        P(j).rmsA = sqrt(mean(a(idx).^2));

        P(j).rmsPrev = sqrt(mean(a(idxPrev).^2));

        P(j).recorrido = max(abs(zdef));

        P(j).rmsFz = sqrt(mean(deltaFz(idx).^2));

        P(j).Fzmin = min(Fz);

    end

end

%% =========================================
% SIMULACION SEMIACTIVA COMPENSADA
% =========================================

function R = simular_semiactiva( ...
    p,k,P,cmin,cmax,Ar,fr,Tf,ventana, ...
    dt,rtol,atol,nstep)

    nk = size(k.Ak,1);

    N = round(Tf/dt);

    t = (0:N)'*dt;

    omega = 2*pi*fr;

    X0 = zeros(4+nk,1);

    opciones = odeset( ...
        'RelTol',rtol, ...
        'AbsTol',atol, ...
        'MaxStep',1/(nstep*fr));

    %% Integracion del modelo semiactivo

    [ts,X] = ode15s( ...
        @(tt,xx) dinamica_sa(tt,xx, ...
        p,k,cmin,cmax,Ar,omega), ...
        t,X0,opciones);

    assert(numel(ts)==numel(t), ...
        'Integracion incompleta.');

    assert(all(isfinite(X(:))), ...
        'Estados no finitos.');

    %% Estados y fuerza de control

    Xm = X(:,1:4);

    Xk = X(:,5:end);

    Y = Xm*p.Cy';

    vsol = Xk*k.Ck'+Y*k.Dk';

    vel = Xm(:,2)-Xm(:,4);

    v1 = (cmin-p.cw)*vel;

    v2 = (cmax-p.cw)*vel;

    vmin = min(v1,v2);

    vmax = max(v1,v2);

    vreal = min(vmax,max(vmin,vsol));

    assert(all(isfinite(vsol)) ...
        && all(isfinite(vreal)), ...
        'Fuerzas no finitas.');

    %% Salidas fisicas

    Q = Xm*p.Cq'+vreal*p.Dqv';

    a = Q(:,1);

    zdef = Q(:,2);

    deltaFz = Q(:,3);

    Fz = p.Fz0+deltaFz;

    potencia = (p.cw*vel+vreal).*vel;

    assert(all(isfinite(Q(:))) ...
        && all(isfinite(potencia)), ...
        'Indicadores fisicos no finitos.');

    %% Ventanas de evaluacion

    Nv = round(ventana/dt);

    Nt = numel(t);

    idx = (Nt-Nv):(Nt-1);

    idxPrev = (Nt-2*Nv):(Nt-Nv-1);

    %% Aceleracion RMS

    rmsSA = sqrt(mean(a(idx).^2));

    rmsPrev = sqrt(mean(a(idxPrev).^2));

    R.rmsA = [P.rmsA rmsSA];

    R.mejora = 100*(1-rmsSA/P.rmsA);

    %% Recorrido y carga vertical

    R.recPas = P.recorrido;

    R.recSA = max(abs(zdef));

    R.relRec = R.recSA/P.recorrido;

    R.rmsFz = sqrt(mean(deltaFz(idx).^2));

    R.relCarga = R.rmsFz/P.rmsFz;

    R.Fzmin = min(Fz);

    R.contacto = P.Fzmin>0 && R.Fzmin>0;

    %% Factibilidad de la fuerza

    epsF = 1e-6;

    fuera = vsol<vmin-epsF ...
        | vsol>vmax+epsF;

    R.fuera = 100*mean(fuera(idx));

    R.vsolMax = max(abs(vsol(idx)));

    R.vrealMax = max(abs(vreal(idx)));

    R.errorFuerza = norm( ...
        vsol(idx)-vreal(idx))/sqrt(Nv);

    %% Disipacion

    R.potenciaMin = min(potencia);

    idxE = t>=Tf-ventana;

    R.energia = trapz(t(idxE),potencia(idxE));

    %% Convergencia de aceleracion

    errA = 100*abs( ...
        [P.rmsA rmsSA]-[P.rmsPrev rmsPrev]) ...
        ./max(abs([P.rmsA rmsSA]),1e-12);

    %% Convergencia de estados y fuerza

    rmsX = vecnorm(Xk(idx,:),2,1)/sqrt(Nv);

    rmsXprev = vecnorm(Xk(idxPrev,:),2,1) ...
        /sqrt(Nv);

    rmsV = norm(vsol(idx))/sqrt(Nv);

    rmsVprev = norm(vsol(idxPrev))/sqrt(Nv);

    R.rmsInterno = [rmsX rmsV];

    rmsInternoPrev = [rmsXprev rmsVprev];

    errInterno = 100*abs( ...
        R.rmsInterno-rmsInternoPrev) ...
        ./max(abs(R.rmsInterno),1e-9);

    R.errorVentana = max([errA errInterno]);

    R.maxEstadoControl = max(abs(Xk(:)));

    R.errorNum = NaN;

    R.cumple = false;

    assert(all(isfinite([R.rmsA R.rmsInterno ...
        R.errorVentana R.mejora R.relRec ...
        R.relCarga R.errorFuerza])), ...
        'Metricas no finitas.');

end

%% =========================================
% CRITERIOS DE ADMISIBILIDAD
% =========================================

function cumple = evaluar_criterios( ...
    R,limMejora,limRecorrido, ...
    limCarga,limVentana,tolPotencia)

    cumple = R.mejora>=limMejora ...
        && R.relRec<=limRecorrido ...
        && R.relCarga<=limCarga ...
        && R.contacto ...
        && R.errorVentana<=limVentana ...
        && R.potenciaMin>=-tolPotencia;

end

%% =========================================
% DINAMICA SEMIACTIVA CON ANTI-WINDUP
% =========================================

function dX = dinamica_sa(t,X,p,k, ...
    cmin,cmax,Ar,omega)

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
