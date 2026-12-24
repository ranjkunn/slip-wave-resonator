function out = inplane_slip
% INPLANE_SLIP  Slip waves in a layer on a half-space, vertical resonators on the surface (in-plane).
%
% Frictionless interface that stays closed; one resonator (mass m, frequency wr) per area A.
% Dispersion relation: the 6x6 determinant of the paper in its expanded form, (P - R)(P + Z') = Q^2.
% It is multiplied through here by factors that remove every pole, so that a change of sign is
% always a root.
%   Om = w/wr,  K = k*cs/wr,  H = wr*h/cs,  F = m*wr/(A*rho*cs)
%   G = mu'/mu,  kap = cs/cs',  nu, nup = Poisson's ratios of layer and half-space
% Only trapped waves (slower than cs') are found. Faster waves radiate into the half-space.
% Draws Figs. 4 and 5 of the paper:
%   Laddha, M., Ranjith, K.: Slip waves beneath a resonant surface
% The dispersion relation was derived by the authors. The gap condition and this script were
% produced with a large language model (Claude, Anthropic), as stated in the paper.
% Runs in MATLAB and in Octave. Change the parameters in the next block.

par.G = 0.25;  par.kap = 0.95;  par.nu = 0.25;  par.nup = 0.25;
F     = 1.5;             % resonator parameter
Hs    = [1.0 3.5];       % layer thicknesses: one below the critical value, one above
Kmax  = 5;  Ommax = 3;  nK = 200;     % plot range and number of wavenumbers
Gs    = [0.25 0.5 1 2 4];             % stiffness ratios of the critical-thickness figure
save_figures = true;

par.e  = (1-2*par.nu)/(2*(1-par.nu));       % (cs/cd)^2 in the layer
par.ep = (1-2*par.nup)/(2*(1-par.nup));     % the same in the half-space
blue = [0 0.45 0.70];  grey = [0.55 0.55 0.55];
K  = linspace(0.02,Kmax,nK);
Hc = critical_H(par);
if isnan(Hc), fprintf('No critical thickness found for these materials.\n');
else,         fprintf('Critical thickness wr*h/cs = %.3f\n',Hc);  end
out.K = K;  out.H = Hs;  out.F = F;  out.par = par;  out.Hc = Hc;

% ---------- Figure 1: frequency against wavenumber ----------
f1 = figure('Units','inches','Position',[1 1 6.85 3.1],'PaperPositionMode','auto');
for j = 1:numel(Hs)
  H = Hs(j);  subplot(1,2,j);  hold on
  if ~isnan(Hc) && H < Hc && 1/par.kap <= plate_speed(par)
    Oe = gap_edge(F,H,par,2*Ommax);
    fprintf('H = %.3g: gap from wr to %.3f wr\n',H,Oe);
    Ot = min(Oe,Ommax);
    fill([par.kap*1 Kmax Kmax par.kap*Ot],[1 1 Ot Ot],[0.85 0.85 0.85],'EdgeColor','none');
    text(0.66*Kmax,(1+Ot)/2,'gap','FontSize',9);
  end
  h3 = fill([0 par.kap*Ommax 0],[0 Ommax Ommax],[0.96 0.93 0.82],'EdgeColor','none');
  W0 = branches(K,0,H,par,Ommax);   h0 = plot(K,W0','--','Color',grey,'LineWidth',1);
  W  = branches(K,F,H,par,Ommax);   h1 = plot(K,W','-','Color',blue,'LineWidth',1.6);
  plot([0 Kmax],[1 1],'k:','LineWidth',0.8);
  axis([0 Kmax 0 Ommax]);  box on;  set(gca,'FontSize',9,'Layer','top');
  xlabel('wavenumber  k c_s / \omega_r');  ylabel('frequency  \omega / \omega_r');
  text(-0.17,1.03,char('a'+j-1),'Units','normalized','FontSize',10,'FontWeight','bold');   % part label
  if j == 2
    legend([h1(1) h0(1) h3],{'with resonators','no resonators','faster than c_s'''}, ...
           'Location','east','FontSize',9);
  end
  out.W{j} = W;  out.W0{j} = W0;
end

% ---------- Figure 2: critical thickness, and upper edge of the gap ----------
f2 = figure('Units','inches','Position',[1 5 6.85 3.1],'PaperPositionMode','auto');
cols = [blue; 0 0.62 0.45; 0.84 0.37 0; 0.5 0.3 0.6; 0.25 0.25 0.25];
subplot(1,2,1);  hold on
k0 = 1/plate_speed(par);  kg = linspace(k0+0.002,1.4,160);
for i = 1:numel(Gs)
  q = par;  q.G = Gs(i);  hc = zeros(size(kg));
  for n = 1:numel(kg), q.kap = kg(n);  hc(n) = critical_H(q);  end
  plot(kg,hc,'-','Color',cols(mod(i-1,5)+1,:),'LineWidth',1.6);
  if i == 1, x = 0.98;  al = {'right','bottom'};  d = 0.04;     % first label above its curve,
  else,      x = 0.76;  al = {'left','top'};      d = -0.04-0.08*(i>2); end % the others below
  [~,n] = min(abs(kg-x));
  text(kg(n),hc(n)+d,sprintf('\\mu''/\\mu = %g',Gs(i)),'FontSize',9,'Color','k', ...
       'HorizontalAlignment',al{1},'VerticalAlignment',al{2});
end
plot([0.4 1.4],[pi/2 pi/2],'k:','LineWidth',0.8);
plot([k0 k0],[0 4],'k-','LineWidth',0.8);  text(0.42,3,'no gap','FontSize',9);
text(1.39,pi/2+0.03,'anti-plane, \pi/2','FontSize',9,'HorizontalAlignment','right','VerticalAlignment','bottom');
axis([0.4 1.4 0 4]);  box on;  set(gca,'FontSize',9);
text(-0.17,1.03,'a','Units','normalized','FontSize',10,'FontWeight','bold');   % part label
xlabel('c_s / c_s''');  ylabel('critical thickness  \omega_r h_c / c_s');

subplot(1,2,2);  hold on
if ~isnan(Hc) && 1/par.kap <= plate_speed(par)
  Hg = linspace(0.03,Hc*0.999,120);  Fs = [0.05 0.5 1.5 10];  hf = zeros(1,4);  lf = cell(1,4);  sty = {'-','--','-.',':'};
  for i = 1:4
    hf(i) = plot(Hg,arrayfun(@(x) gap_edge(Fs(i),x,par,12),Hg),sty{i},'Color',cols(i,:),'LineWidth',1.6);
    lf{i} = sprintf('F = %g',Fs(i));
  end
  plot([Hc Hc],[1 5],'k-','LineWidth',0.8);
  axis([0 1.1*Hc 1 5]);  legend(hf,lf,'Location','northeast','FontSize',9);
end
box on;  set(gca,'FontSize',9);
xlabel('layer thickness  \omega_r h / c_s');  ylabel('upper edge of gap  \omega / \omega_r');
text(-0.17,1.03,'b','Units','normalized','FontSize',10,'FontWeight','bold');   % part label

if save_figures
  for ax = findall([f1 f2],'Type','axes','Tag','')'   % room for labels
    p = get(ax,'Position');  set(ax,'Position',[p(1) 0.18 p(3) 0.74]);
  end
  print(f1,'inplane_dispersion.png','-dpng','-r200');
  print(f2,'inplane_gap.png','-dpng','-r200');
  print(f1,'inplane_dispersion.eps','-depsc');   % vector copies for the journal
  print(f2,'inplane_gap.eps','-depsc');
end
end

% ======================================================================
function c = plate_speed(par)
% Low-frequency extensional (plate) speed of the layer over cs.
c = 2*sqrt(1-par.e);
end

function f = disp_fun(K,Om,F,H,par)
% Dispersion function, real and free of poles for K >= kap*Om. F = Inf: surface clamped vertically.
K = complex(K);  p = sqrt(K.^2-par.e*Om.^2);  q = sqrt(K.^2-Om.^2);  Op = par.kap*Om;
pp = sqrt(K.^2-par.ep*Op.^2);  qp = sqrt(K.^2-Op.^2);
a = (K.^2+q.^2).^2;  b = 4*K.^2.*p.*q;
[Sp,Cp,xp] = scaled(p*H);  [Sq,Cq,xq] = scaled(q*H);          % hyperbolic functions, no overflow
Z  = -par.G*((K.^2+qp.^2).^2-4*K.^2.*pp.*qp)./(pp.*Op.^2);
PS = -(a.*Cp.*Sq-b.*Cq.*Sp)./(p.*Om.^2);                       % P * sinh * sinh
SS = Sp.*Sq;
PQ = ((a.^2+b.^2).*SS-2*a.*b.*(Cp.*Cq-xp.*xq))./(p.*Om.^2).^2; % (P^2-Q^2) * sinh * sinh
if isinf(F),    f = PS+Z.*SS;
elseif F == 0,  f = PQ+Z.*PS;
else,           f = (1-Om.^2).*(PQ+Z.*PS)-F*Om.^2.*(PS+Z.*SS);
end
f = real(f.*p./q);
end

function [S,C,x] = scaled(z)
% sinh(z), cosh(z) and 1, each times exp(-Re z).
u = exp(1i*imag(z));  v = exp(-2*real(z)-1i*imag(z));
S = (u-v)/2;  C = (u+v)/2;  x = exp(-real(z));
end

function W = branches(K,F,H,par,Ommax)
% At each K, every root in Om below min(Ommax, K/kap), sorted. Row n of W is branch n.
W = NaN(1,numel(K));
for i = 1:numel(K)
  top = min(Ommax,K(i)/par.kap*(1-1e-9));
  Om  = linspace(0.02*min(1,K(i)),top,1000);
  g   = @(x) disp_fun(K(i),x,F,H,par);
  f   = g(Om);
  % a pair of close roots shows as a dip of |f| without a change of sign: look there more finely
  d = find(abs(f(2:end-1)) < abs(f(1:end-2)) & abs(f(2:end-1)) < abs(f(3:end)) ...
           & f(1:end-2).*f(3:end) > 0)+1;
  for m = d, Om = [Om linspace(Om(m-1),Om(m+1),200)]; end
  Om = unique(Om);  f = g(Om);
  s  = find(f(1:end-1).*f(2:end) < 0);  lo = Om(s);  hi = Om(s+1);  fl = f(s);
  for it = 1:45                                          % bisection, all brackets at once
    mid = (lo+hi)/2;  fm = g(mid);  up = fl.*fm > 0;
    lo(up) = mid(up);  fl(up) = fm(up);  hi(~up) = mid(~up);
  end
  n = numel(lo);
  if n > size(W,1), W(end+1:n,:) = NaN; end
  W(1:n,i) = lo(:);
end
end

function Hc = critical_H(par)
% Smallest H at which a trapped wave exists at resonance with the surface clamped (c = cs').
H = linspace(0.005,4,1500);  f = disp_fun(par.kap*(1+1e-10),1,Inf,H,par);
s = find(f(1:end-1).*f(2:end) < 0,1);
if isempty(s), Hc = NaN;
else, Hc = fzero(@(x) disp_fun(par.kap*(1+1e-10),1,Inf,x,par),[H(s) H(s+1)]); end
end

function Oe = gap_edge(F,H,par,top)
% Upper edge of the gap: the lowest frequency above resonance at which a wave enters at c = cs'.
Om = linspace(1+1e-6,top,4000);  g = @(x) disp_fun(par.kap*(1+1e-10)*x,x,F,H,par);
f  = g(Om);  s = find(f(1:end-1).*f(2:end) < 0,1);
if isempty(s), Oe = NaN; else, Oe = fzero(g,[Om(s) Om(s+1)]); end
end
