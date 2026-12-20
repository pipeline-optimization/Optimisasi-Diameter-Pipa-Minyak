clc;
clear;
close all;

%% PARAMETER STUDI

L = 5000;
Q = 0.05;
rho = 850;
mu = 0.003;
epsilon = 0.000045;
g = 9.81;
eta = 0.75;
Hs = 30;
K = 10;
t = 6000;
ce = 1500;
CRF = 0.10;
C0 = 1800000;
n = 1.2;

% Diameter referensi (asumsi tambahan)
Dref = 0.20;

% Batas diameter
Dmin = 0.15;
Dmax = 0.36;

% Batas kecepatan
vmin = 0.5;
vmax = 3;
%% MODEL MATEMATIKA

% Kecepatan aliran
v = @(D) 4*Q./(pi*D.^2);

% Reynolds Number
Re = @(D) rho.*v(D).*D./mu;

% Faktor gesekan Haaland
f = @(D) (-1.8.*log10(...
    (epsilon./(3.7.*D)).^1.11 ...
    + 6.9./Re(D))).^(-2);

% Major head loss
hf = @(D) f(D).*L./D.*v(D).^2./(2*g);

% Minor head loss
hm = @(D) K.*v(D).^2./(2*g);

% Total head
H = @(D) Hs + hf(D) + hm(D);

% Daya masukan pompa (kW)
P = @(D) rho*g*Q.*H(D)./(1000*eta);

% Biaya investasi tahunan
Cinv = @(D) CRF*L*C0.*(D./Dref).^n;

% Biaya energi tahunan
Cenergy = @(D) P(D).*t.*ce;

% Total biaya tahunan
Ctotal = @(D) Cinv(D) + Cenergy(D);

% Penyesuaian batas diameter
lb = max(Dmin,sqrt(4*Q/(pi*vmax)));
ub = min(Dmax,sqrt(4*Q/(pi*vmin)));
%% METODE GOLDEN SECTION

xl = lb;
xu = ub;

R = (sqrt(5)-1)/2;
tol = 1e-8;
iterasi = 0;

x1 = xu - R*(xu-xl);
x2 = xl + R*(xu-xl);

C1 = Ctotal(x1);
C2 = Ctotal(x2);

while (xu-xl) > tol

    if C1 <= C2
        xu = x2;
        x2 = x1;
        C2 = C1;

        x1 = xu - R*(xu-xl);
        C1 = Ctotal(x1);

    else
        xl = x1;
        x1 = x2;
        C1 = C2;

        x2 = xl + R*(xu-xl);
        C2 = Ctotal(x2);
    end

    iterasi = iterasi + 1;

end

% Hasil optimum
Dopt = (xl+xu)/2;
Copt = Ctotal(Dopt);

%% TAMPILKAN HASIL

fprintf('\nHASIL GOLDEN SECTION\n');
fprintf('Jumlah iterasi = %d\n',iterasi);
fprintf('Diameter optimum = %.6f m\n',Dopt);
fprintf('Biaya minimum = Rp %.2f/tahun\n',Copt);
fprintf('Kecepatan = %.4f m/s\n',v(Dopt));
fprintf('Reynolds Number = %.2f\n',Re(Dopt));
fprintf('Faktor gesekan = %.6f\n',f(Dopt));
fprintf('Total head = %.4f m\n',H(Dopt));
fprintf('Daya pompa = %.4f kW\n',P(Dopt));
%% GRAFIK OPTIMISASI

D = linspace(lb,ub,1000);

figure;

plot(D,Cinv(D)/1e6,'b--','LineWidth',2);
hold on;

plot(D,Cenergy(D)/1e6,'r--','LineWidth',2);

plot(D,Ctotal(D)/1e6,'k','LineWidth',2);

plot(Dopt,Copt/1e6,'go',...
    'MarkerSize',10,'MarkerFaceColor','g');

xlabel('Diameter Pipa (m)');
ylabel('Biaya (Juta Rp/tahun)');
title('Optimisasi Diameter Pipa Minyak');

legend('Biaya Investasi','Biaya Energi',...
    'Total Biaya','Titik Optimum');

grid on;
% Pengaturan tampilan grafik
set(gcf,'Color','white');
set(gca,'Color','white');
set(gca,'XColor','black','YColor','black');
set(get(gca,'Title'),'Color','black');
set(get(gca,'XLabel'),'Color','black');
set(get(gca,'YLabel'),'Color','black');

lgd = legend;
set(lgd,'Color','white','TextColor','black');
% Menyimpan grafik 300 DPI
exportgraphics(gcf,'Grafik_Golden_Section.png',...
    'Resolution',300);
%% METODE GENETIC ALGORITHM

rng(42);

popSizeGA = 40;
maxGenGA = 80;
pcGA = 0.85;
pmGA = 0.25;

% Membentuk populasi awal
popGA = lb + (ub-lb)*rand(popSizeGA,1);

bestHistoryGA = zeros(maxGenGA+1,1);

for genGA = 0:maxGenGA

    % Evaluasi fungsi objektif
    costGA = arrayfun(Ctotal,popGA);

    [Cga,idxGA] = min(costGA);
    Dga = popGA(idxGA);

    bestHistoryGA(genGA+1) = Cga;

    if genGA == maxGenGA
        break;
    end

    newPopGA = zeros(popSizeGA,1);

    % Elitisme
    newPopGA(1) = Dga;

    for iGA = 2:popSizeGA

        % Seleksi parent pertama
        idx1 = randperm(popSizeGA,3);
        [~,j1] = min(costGA(idx1));
        parent1 = popGA(idx1(j1));

        % Seleksi parent kedua
        idx2 = randperm(popSizeGA,3);
        [~,j2] = min(costGA(idx2));
        parent2 = popGA(idx2(j2));

        % Crossover
        if rand < pcGA
            alphaGA = rand;
            childGA = alphaGA*parent1 + ...
                      (1-alphaGA)*parent2;
        else
            childGA = parent1;
        end

        % Mutasi
        if rand < pmGA
            sigmaGA = 0.1*(ub-lb)* ...
                (1-genGA/maxGenGA);
            childGA = childGA + sigmaGA*randn;
        end

        % Memenuhi batas diameter
        childGA = max(lb,min(ub,childGA));

        newPopGA(iGA) = childGA;
    end

    popGA = newPopGA;

end

%% HASIL GENETIC ALGORITHM

fprintf('\nHASIL GENETIC ALGORITHM\n');
fprintf('Jumlah generasi = %d\n',maxGenGA);
fprintf('Diameter optimum = %.6f m\n',Dga);
fprintf('Biaya minimum = Rp %.2f/tahun\n',Cga);

%% GRAFIK KONVERGENSI GENETIC ALGORITHM

figure;

plot(0:maxGenGA,bestHistoryGA/1e6,...
    'b-','LineWidth',2);

xlabel('Generasi');
ylabel('Biaya Minimum (Juta Rp/tahun)');
title('Konvergensi Genetic Algorithm');

grid on;
xlim([0 maxGenGA]);

% Mengatur tampilan grafik menjadi putih
set(gcf,'Color','white');
set(gca,'Color','white');
set(gca,'XColor','black','YColor','black');
set(get(gca,'Title'),'Color','black');
set(get(gca,'XLabel'),'Color','black');
set(get(gca,'YLabel'),'Color','black');

% Menyimpan grafik untuk PPT
exportgraphics(gcf,...
    'Grafik_Konvergensi_GA.png','Resolution',300);

%% PERBANDINGAN GOLDEN SECTION DAN GA

Metode = {'Golden Section'; 'Genetic Algorithm'};
Diameter_m = [Dopt; Dga];
Biaya_Rp_Tahun = [Copt; Cga];
Iterasi_Generasi = [iterasi; maxGenGA];

TabelHasil = table(Metode,Diameter_m,...
    Biaya_Rp_Tahun,Iterasi_Generasi);

fprintf('\nPERBANDINGAN KEDUA METODE\n');
disp(TabelHasil);

% Menghitung selisih hasil
selisihD = abs(Dga-Dopt);
selisihC = abs(Cga-Copt);

persenD = (selisihD/Dopt)*100;
persenC = (selisihC/Copt)*100;

fprintf('Selisih diameter = %.10f m\n',selisihD);
fprintf('Selisih biaya = Rp %.6f\n',selisihC);
fprintf('Selisih relatif diameter = %.8f %%\n',persenD);
fprintf('Selisih relatif biaya = %.8f %%\n',persenC);

% Jumlah evaluasi fungsi selama pencarian
fprintf('Evaluasi Golden Section = %d\n',iterasi+2);
fprintf('Evaluasi GA = %d\n',popSizeGA*(maxGenGA+1));

% Menyimpan tabel hasil
writetable(TabelHasil,'Perbandingan_Hasil.csv');