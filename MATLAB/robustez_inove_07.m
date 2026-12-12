
%% ROBUSTEZ PARAMETRICA H INFINITO - INOVE 1:5
% Controlador fijo: caso 4 verificado
% Incertidumbre independiente en ms y mus
% Evaluacion del modelo lineal y no lineal ER

clear;
clc;
close all;

%% 1. CARGAR MODELO Y CONTROLADOR

M = load('modelo_inove.mat');

K0 = load('controlador_hinf.mat');

S = load('resultados_simulacion_lineal.mat');

R = load('resultados_ajuste_ponderaciones.mat');

V = load('verificacion_caso4.mat');

assert(V.admisible,'El caso 4 no ha sido verificado.');

P = V.P;

C = R.C;

nk = size(P.Ak,1);

%% 2. INCERTIDUMBRE PARAMETRICA

factores = [0.8 1.0 1.2];

Ncasos = numel(factores)^2;

frecuencias = S.frecuencias(:);

Nf = numel(frecuencias);

% Configuracion refinada del codigo 6

dt = S.dt/2;

t = (0:dt:S.Tf)';

nt = numel(t);

n10 = round(10/dt);

idx = (nt-n10):(nt-1);

idxAnterior = (nt-2*n10):(nt-n10-1);

opciones = odeset('RelTol',1e-9,'AbsTol',1e-11,'MaxStep',5*dt);

%% 3. ALMACENAMIENTO

MS = zeros(Ncasos,1);

MUS = zeros(Ncasos,1);

Gamma = nan(Ncasos,1);

PoloDominante = nan(Ncasos,1);

MejoraMedia = nan(Ncasos,1);

MejoraMinima = nan(Ncasos,1);

FzMinima = nan(Ncasos,1);

FactorRecMax = nan(Ncasos,1);

FactorCargaMax = nan(Ncasos,1);

PeriodoMax = nan(Ncasos,1);

Estable = false(Ncasos,1);

Simulado = false(Ncasos,1);

Admisible = false(Ncasos,1);

Objetivo5 = false(Ncasos,1);

Estado = strings(Ncasos,1);

Detalle = table();

caso = 0;

ErrorNominal = NaN;

%% 4. COMBINACIONES DE MASAS

for i = 1:numel(factores)

    for j = 1:numel(factores)

        caso = caso+1;

        %% 4.1 PARAMETROS MODIFICADOS

        Q = M;

        Q.ms = M.ms*factores(i);

        Q.mus = M.mus*factores(j);

        Q.Fz0 = (Q.ms+Q.mus)*9.81;

        MS(caso) = Q.ms;

        MUS(caso) = Q.mus;

        fprintf('\n========================================\n');

        fprintf('CASO DE ROBUSTEZ %d DE %d\n',caso,Ncasos);

        fprintf('ms = %.4f kg\n',Q.ms);

        fprintf('mus = %.4f kg\n',Q.mus);

        try

            %% 4.2 ACTUALIZAR MODELO FISICO

            a2 = [-Q.ke/Q.ms -Q.c0/Q.ms 0 Q.c0/Q.ms];

            a4 = [Q.ke/Q.mus Q.c0/Q.mus -Q.kt/Q.mus -Q.c0/Q.mus];

            Q.Ap = [0 1 0 -1; a2; 0 0 0 1; a4];

            Q.Bv = [0; -1/Q.ms; 0; 1/Q.mus];

            Q.Cq = [a2; 1 0 0 0; 0 0 -Q.kt 0; 0 0 0 0];

            Q.Dqv = [-1/Q.ms; 0; 0; 1];

            %% 4.3 ESTABILIDAD LINEAL

            % Las matrices del controlador permanecen fijas.

            A11 = Q.Ap+Q.Bv*P.Dk*Q.Cy;

            A12 = Q.Bv*P.Ck;

            A21 = P.Bk*Q.Cy;

            A22 = P.Ak;

            Acl = [A11 A12; A21 A22];

            polos = eig(Acl);

            PoloDominante(caso) = max(real(polos));

            Estable(caso) = all(real(polos)<0);

            fprintf('Polo dominante: %.8f\n',PoloDominante(caso));

            fprintf('Estabilidad lineal: %d\n',Estable(caso));

            %% 4.4 NORMA H INFINITO

            % Mismas ponderaciones y normalizacion
            % para todas las combinaciones.

            if Estable(caso)

                Bcl = [Q.Ep*K0.w_ref; zeros(nk,1)];

                C11 = Q.Cq+Q.Dqv*P.Dk*Q.Cy;

                C12 = Q.Dqv*P.Ck;

                Ccl = P.W*[C11 C12];

                Tzd = ss(Acl,Bcl,Ccl,zeros(4,1));

                Gamma(caso) = hinfnorm(Tzd,1e-6);

            else

                Gamma(caso) = Inf;

            end

            fprintf('Norma H infinito: %.6f\n',Gamma(caso));

            %% 4.5 MODELO PASIVO MODIFICADO

            Gpas = ss(Q.Ap,Q.Ep,Q.Cq,zeros(4,1));

            %% 4.6 INDICADORES POR FRECUENCIA

            RMS_pas = zeros(Nf,1);

            RMS_ER = zeros(Nf,1);

            Mejora = zeros(Nf,1);

            RecPas = zeros(Nf,1);

            RecER = zeros(Nf,1);

            RMSFzPas = zeros(Nf,1);

            RMSFzER = zeros(Nf,1);

            Fzmin = zeros(Nf,1);

            FzminPas = zeros(Nf,1);

            FueraER = zeros(Nf,1);

            ErrorPeriodo = zeros(Nf,1);

            EnergiaNE = zeros(Nf,1);

            PotenciaNegativa = zeros(Nf,1);

            %% 4.7 ENSAYOS TEMPORALES

            for k = 1:Nf

                f = frecuencias(k);

                omega = 2*pi*f;

                fprintf('Simulacion a %.1f Hz\n',f);

                w = S.Ar*omega*cos(omega*t);

                % Suspension pasiva

                qp = lsim(Gpas,w,t);

                % Suspension semiactiva ER

                X0 = zeros(5+nk,1);

                fun = @(tt,X) dinamica_ER(tt,X,Q,P,S.Ar,omega,C.tolF);

                [ts,X] = ode15s(fun,t,X0,opciones);

                assert(numel(ts)==nt,'Integracion incompleta.');

                assert(abs(ts(end)-t(end))<1e-8,'Tiempo final incorrecto.');

                assert(all(isfinite(X(:))),'Estados no finitos.');

                %% VARIABLES FISICAS

                x = X(:,1:4);

                FER = X(:,5);

                xK = X(:,6:end);

                qER = x*Q.Cq.'+FER*Q.Dqv.';

                %% ACELERACION RMS

                RMS_pas(k) = sqrt(mean(qp(idx,1).^2));

                RMS_ER(k) = sqrt(mean(qER(idx,1).^2));

                Mejora(k) = 100*(1-RMS_ER(k)/RMS_pas(k));

                %% RECORRIDO MAXIMO

                RecPas(k) = 1000*max(abs(qp(:,2)));

                RecER(k) = 1000*max(abs(qER(:,2)));

                %% VARIACION DE CARGA VERTICAL

                RMSFzPas(k) = sqrt(mean(qp(idx,3).^2));

                RMSFzER(k) = sqrt(mean(qER(idx,3).^2));

                Fzmin(k) = min(Q.Fz0+qER(:,3));

                FzminPas(k) = min(Q.Fz0+qp(:,3));

                %% FUERZA SOLICITADA

                y = x*Q.Cy.';

                v = xK*P.Ck.'+y*P.Dk.';

                dzdef = x(:,2)-x(:,4);

                rho = tanh(Q.k1*x(:,1)+Q.c1*dzdef);

                capacidad = Q.fc*rho;

                Fmin = min(0,capacidad);

                Fmax = max(0,capacidad);

                fuera = (v<Fmin-C.tolF) | (v>Fmax+C.tolF);

                FueraER(k) = 100*mean(fuera(idx));

                %% COMPROBAR PWM

                vlim = min(Fmax,max(Fmin,v));

                u = zeros(nt,1);

                ind = abs(capacidad)>C.tolF;

                u(ind) = vlim(ind)./capacidad(ind);

                u = min(1,max(0,u));

                assert(all(u>=0 & u<=1),'PWM fuera del intervalo.');

                %% COMPROBAR PERIODICIDAD

                diferencia = qER(idx,1)-qER(idxAnterior,1);

                ErrorPeriodo(k) = 100*sqrt(mean(diferencia.^2))/max(RMS_ER(k),eps);

                %% COMPORTAMIENTO ENERGETICO

                Fne = Q.c0*dzdef+FER;

                Pne = Fne.*dzdef;

                idxE = (nt-n10):nt;

                EnergiaNE(k) = trapz(t(idxE),Pne(idxE));

                PotenciaNegativa(k) = 100*mean(Pne(idx)<-1e-9);

            end

            %% 4.8 INDICADORES RELATIVOS

            FactorRecorrido = RecER./RecPas;

            FactorCarga = RMSFzER./RMSFzPas;

            assert(all(isfinite(Mejora)),'Mejora no finita.');

            assert(all(isfinite(FactorRecorrido)),'Recorrido no finito.');

            assert(all(isfinite(FactorCarga)),'Carga no finita.');

            MejoraMedia(caso) = mean(Mejora);

            MejoraMinima(caso) = min(Mejora);

            FzMinima(caso) = min(Fzmin);

            FactorRecMax(caso) = max(FactorRecorrido);

            FactorCargaMax(caso) = max(FactorCarga);

            PeriodoMax(caso) = max(ErrorPeriodo);

            %% 4.9 REPRODUCIR CASO NOMINAL

            if i==2 && j==2

                diferencia = abs(RMS_ER-V.Resultados.RMS_Refinado);

                referencia = max(abs(V.Resultados.RMS_Refinado),eps);

                ErrorNominal = 100*max(diferencia./referencia);

                fprintf('Error respecto al codigo 6: %.8f %%\n',ErrorNominal);

                assert(ErrorNominal<C.error_dt_max,'El caso nominal no reproduce el codigo 6.');

            end

            %% 4.10 CRITERIOS DE ROBUSTEZ

            contacto = all(Fzmin>0) && all(FzminPas>0);

            aceleracion = all(Mejora>=-C.empeoramiento_max);

            recorrido = all(FactorRecorrido<=C.factor_recorrido_max);

            carga = all(FactorCarga<=C.factor_carga_max);

            periodicidad = all(ErrorPeriodo<=C.periodicidad_max);

            Simulado(caso) = true;

            Admisible(caso) = Estable(caso) && contacto && aceleracion && recorrido && carga && periodicidad;

            Objetivo5(caso) = Admisible(caso) && MejoraMedia(caso)>=C.mejora_media_min;

            if Admisible(caso)

                Estado(caso) = "ADMISIBLE";

            else

                Estado(caso) = "NO ADMISIBLE";

            end

            %% 4.11 RESULTADOS DETALLADOS

            T = table(frecuencias,RMS_pas,RMS_ER,Mejora);

            T.Properties.VariableNames = {'Frecuencia_Hz','RMS_pasiva','RMS_ER','Mejora_pct'};

            T.Caso = repmat(caso,Nf,1);

            T.ms_kg = repmat(Q.ms,Nf,1);

            T.mus_kg = repmat(Q.mus,Nf,1);

            T.Recorrido_pasiva_mm = RecPas;

            T.Recorrido_ER_mm = RecER;

            T.RMS_DeltaFz_pasiva_N = RMSFzPas;

            T.RMS_DeltaFz_ER_N = RMSFzER;

            T.Fzmin_pasiva_N = FzminPas;

            T.Fzmin_ER_N = Fzmin;

            T.FactorRecorrido = FactorRecorrido;

            T.FactorCarga = FactorCarga;

            T.Fuera_ER_pct = FueraER;

            T.ErrorPeriodo_pct = ErrorPeriodo;

            T.EnergiaNoElastica_J = EnergiaNE;

            T.PotenciaNegativa_pct = PotenciaNegativa;

            if isempty(Detalle)

                Detalle = T;

            else

                Detalle = [Detalle; T];

            end

            %% 4.12 PRESENTACION DEL CASO

            fprintf('Mejora media ER: %.6f %%\n',MejoraMedia(caso));

            fprintf('Peor mejora ER: %.6f %%\n',MejoraMinima(caso));

            fprintf('Carga vertical minima: %.6f N\n',FzMinima(caso));

            fprintf('Estado: %s\n',char(Estado(caso)));

        catch ME

            Estado(caso) = "ERROR NUMERICO";

            Simulado(caso) = false;

            Admisible(caso) = false;

            Objetivo5(caso) = false;

            fprintf('Error en el caso %d:\n',caso);

            fprintf('%s\n',ME.message);

            if i==2 && j==2

                rethrow(ME);

            end

        end

    end

end

%% 5. TABLA GENERAL DE ROBUSTEZ

Resumen = table((1:Ncasos)',MS,MUS);

Resumen.Properties.VariableNames = {'Caso','ms_kg','mus_kg'};

Resumen.Gamma = Gamma;

Resumen.PoloDominante = PoloDominante;

Resumen.MejoraMedia_pct = MejoraMedia;

Resumen.MejoraMinima_pct = MejoraMinima;

Resumen.Fzmin_N = FzMinima;

Resumen.FactorRecorridoMax = FactorRecMax;

Resumen.FactorCargaMax = FactorCargaMax;

Resumen.ErrorPeriodoMax_pct = PeriodoMax;

Resumen.Estable = Estable;

Resumen.Simulado = Simulado;

Resumen.Admisible = Admisible;

Resumen.Objetivo5 = Objetivo5;

Resumen.Estado = Estado;

fprintf('\n========================================\n');

fprintf(' RESULTADOS DE ROBUSTEZ PARAMETRICA\n');

fprintf('========================================\n');

disp(Resumen);

%% 6. EVALUACION GENERAL

fprintf('\nCasos lineales estables: %d/%d\n',sum(Estable),Ncasos);

fprintf('Simulaciones completadas: %d/%d\n',sum(Simulado),Ncasos);

fprintf('Casos admisibles: %d/%d\n',sum(Admisible),Ncasos);

fprintf('Casos con objetivo del 5 por ciento: %d/%d\n',sum(Objetivo5),Ncasos);

fprintf('Peor parte real de los polos: %.8f\n',max(PoloDominante,[],'omitnan'));

fprintf('Mayor norma H infinito: %.8f\n',max(Gamma,[],'omitnan'));

fprintf('Error de reproduccion nominal: %.8f %%\n',ErrorNominal);

if any(Simulado)

    fprintf('Menor mejora individual: %.6f %%\n',min(MejoraMinima(Simulado)));

    fprintf('Menor carga vertical ER: %.6f N\n',min(FzMinima(Simulado)));

end

if all(Estable) && all(Simulado) && all(Admisible)

    fprintf('\nTODOS LOS CASOS EVALUADOS SON ADMISIBLES.\n');

else

    fprintf('\nEXISTEN CASOS NO ADMISIBLES O NO CONCLUYENTES.\n');

end

%% 7. MAPA DE DESEMPENO SEMIACTIVO

datos = reshape(MejoraMedia,3,3).';

% Los casos incompletos no se representan como cero.

datos(~reshape(Simulado,3,3).') = NaN;

figure('Color','w','Position',[100 100 750 600]);

h = imagesc(datos);

set(h,'AlphaData',isfinite(datos));

set(gca,'Color',[0.85 0.85 0.85]);

colorbar;

axis equal tight;

set(gca,'YDir','normal');

xticks(1:3);

yticks(1:3);

xticklabels({'0.200','0.250','0.300'});

yticklabels({'1.816','2.270','2.724'});

xlabel('Masa no suspendida [kg]');

ylabel('Masa suspendida [kg]');

title('Robustez: reduccion media de aceleracion RMS [%]');

for i = 1:3

    for j = 1:3

        if isfinite(datos(i,j))

            etiqueta = sprintf('%.2f %%',datos(i,j));

        else

            etiqueta = 'N/D';

        end

        text(j,i,etiqueta,'HorizontalAlignment','center','FontWeight','bold','Color','k');

    end

end

exportgraphics(gcf,'robustez_masas_inove.png','Resolution',300);

%% 8. GUARDAR RESULTADOS

writetable(Resumen,'resumen_robustez_inove.csv');

writetable(Detalle,'detalle_robustez_inove.csv');

save('resultados_robustez_inove.mat','Resumen','Detalle','factores','P','ErrorNominal');

fprintf('\nEvaluacion de robustez finalizada.\n');

%% ========================================
% FUNCION LOCAL: DINAMICA NO LINEAL ER
% ========================================

function dX = dinamica_ER(t,X,Q,P,Ar,omega,tolF)

    %% ESTADOS

    x = X(1:4);

    FER = X(5);

    xK = X(6:end);

    %% CONTROLADOR FIJO

    y = Q.Cy*x;

    dxK = P.Ak*xK+P.Bk*y;

    v = P.Ck*xK+P.Dk*y;

    %% MODELO ER

    rho = tanh(Q.k1*x(1)+Q.c1*(x(2)-x(4)));

    capacidad = Q.fc*rho;

    Fmin = min(0,capacidad);

    Fmax = max(0,capacidad);

    vlim = min(Fmax,max(Fmin,v));

    %% ADAPTACION FUERZA-PWM

    if abs(capacidad)>tolF

        u = vlim/capacidad;

    else

        u = 0;

    end

    u = min(1,max(0,u));

    %% DINAMICA INTERNA ER

    dFER = (-FER+capacidad*u)/Q.tau;

    %% PERTURBACION DE CARRETERA

    w = Ar*omega*cos(omega*t);

    %% DINAMICA MECANICA MODIFICADA

    dx = Q.Ap*x+Q.Bv*FER+Q.Ep*w;

    %% SISTEMA INTERCONECTADO

    dX = [dx; dFER; dxK];

end
