function antiplane_slip
% ANTIPLANE_SLIP  Slip waves in a layer on a half-space, resonators on the surface (anti-plane).
%
% Frictionless interface; one mass-spring resonator (mass m, frequency wr) per area A.
% Dispersion relation: mu*alpha*tanh(alpha*h) = R. It is solved explicitly, no root-finding.
% The half-space does not enter. c is the shear wave speed of the layer, c_s in the paper.
%   Om = w/wr,  K = k*c/wr,  H = wr*h/c,  F = m*wr/(A*rho*c)
%   slower than c:  X =  q*tanh(q)/H,     Om^2 = X/(F+X),  K^2 = Om^2 + (q/H)^2
%   faster than c:  X = -th*tan(th)/H,    Om^2 = X/(F+X),  K^2 = Om^2 - (th/H)^2
% A gap above resonance exists only if H < pi/2; its upper edge solves
%   tan(Om*H) = F*Om/(Om^2-1).
% Draws Figs. 2 and 3 of the paper:
%   Laddha, M., Ranjith, K.: Slip waves beneath a resonant surface
% The dispersion relation was derived by the authors. The gap condition and this script were
% produced with a large language model (Claude, Anthropic), as stated in the paper.
% Runs in MATLAB and in Octave. Change the parameters in the next block.

F    = 1.5;             % resonator parameter
Hs   = [0.848 2.5];     % layer thicknesses: one below pi/2, one above
Kmax = 6;  Ommax = 4;   % plot range
Fs   = [0.05 0.5 1.5 10];    % curves of the gap-edge figure
save_figures = true;

% ---------- Figure 1: frequency against wavenumber ----------
f1 = figure('Units','inches','Position',[1 1 6.85 3.1],'PaperPositionMode','auto');
for j = 1:numel(Hs)
  H = Hs(j);  subplot(1,2,j);  hold on
  if H < pi/2                                   % shade the gap
    Oc = gap_edge(F,H);
    fill([0 Kmax Kmax 0],[1 1 Oc Oc],[0.88 0.88 0.88],'EdgeColor','none');
    text(0.62*Kmax,(1+Oc)/2,'gap','FontSize',9);
  end
  K = linspace(0,Kmax,400);
  for n = 0:ceil(Ommax*H/pi)                    % no resonators: theta = n*pi
    h0 = plot(K,sqrt(K.^2+(n*pi/H)^2),'--','Color',[0.55 0.55 0.55],'LineWidth',1);
  end
  q = [linspace(0,3,600) linspace(3.01,Kmax*H+1,600)];     % slower than c
  X = q.*tanh(q)/H;  Om = sqrt(X./(F+X));
  h1 = plot(sqrt(Om.^2+(q/H).^2),Om,'-','Color',[0 0.45 0.70],'LineWidth',2.4);
  for n = 0:ceil(Ommax*H/pi)+1                  % faster than c, half an interval of theta at a time
    for side = [-0.5 0]                         % -0.5: below resonance,  0: above
      if n+side < 0, continue, end
      th = (n+side)*pi + (pi/2)*linspace(1e-7,1-1e-7,200001);
      X  = -th.*tan(th)/H;  Om2 = X./(F+X);  K2 = Om2-(th/H).^2;
      [Kp,Op] = trim_branch(K2,Om2,Ommax);
      if ~isempty(Kp)
        h2 = plot(Kp,Op,'-','Color',[0.84 0.37 0],'LineWidth',1.1);
      end
    end
  end
  plot([0 Kmax],[1 1],'k:','LineWidth',0.8);
  axis([0 Kmax 0 Ommax]);  box on;  set(gca,'FontSize',9);
  xlabel('wavenumber  k c_s / \omega_r');  ylabel('frequency  \omega / \omega_r');
  text(-0.17,1.03,char('a'+j-1),'Units','normalized','FontSize',10,'FontWeight','bold');   % part label
  if j == 2
    legend([h1 h2 h0],{'slower than c_s','faster than c_s','no resonators'}, ...
           'Location','east','FontSize',9);
  end
end

% ---------- Figure 2: upper edge of the gap against layer thickness ----------
f2 = figure('Units','inches','Position',[1 5 3.5 3.0],'PaperPositionMode','auto');
axes('Units','normalized','Position',[0.15 0.18 0.78 0.76]);  hold on
Hg = linspace(0.02,pi/2-0.002,300);  cols = [0 0.45 0.70; 0 0.62 0.45; 0.84 0.37 0; 0.5 0.3 0.6];
sty = {'-','--','-.',':'};
hh = zeros(1,numel(Fs));  lab = cell(1,numel(Fs));
for i = 1:numel(Fs)
  hh(i)  = plot(Hg,arrayfun(@(x) gap_edge(Fs(i),x),Hg),sty{mod(i-1,4)+1},'Color',cols(mod(i-1,4)+1,:),'LineWidth',1.6);
  lab{i} = sprintf('F = %g',Fs(i));
end
plot([pi/2 pi/2],[1 6],'k-','LineWidth',0.8);  text(pi/2-0.05,2.0,'H = \pi/2','FontSize',9,'Rotation',90);
axis([0 1.7 1 6]);  box on;  set(gca,'FontSize',9);
xlabel('layer thickness  \omega_r h / c_s');  ylabel('upper edge of gap  \omega / \omega_r');
legend(hh,lab,'Location','northeast','FontSize',9);

if save_figures
  for ax = findall(f1,'Type','axes','Tag','')'   % room for labels
    p = get(ax,'Position');  set(ax,'Position',[p(1) 0.18 p(3) 0.74]);
  end
  print(f1,'antiplane_dispersion.png','-dpng','-r200');
  print(f2,'antiplane_gap_edge.png','-dpng','-r200');
  print(f1,'antiplane_dispersion.eps','-depsc');   % vector copies for the journal
  print(f2,'antiplane_gap_edge.eps','-depsc');
end
end

function Oc = gap_edge(F,H)
% Upper edge of the gap for H < pi/2. The function below is negative at Om = 1,
% positive at Om = pi/(2H), and has no pole between them.
  g  = @(O) (O.^2-1).*sin(O*H) - F*O.*cos(O*H);
  Oc = fzero(g,[1 pi/(2*H)]);
end

function [Kp,Op] = trim_branch(K2,Om2,Ommax)
% Keep the propagating part (K^2 >= 0, 0 < Om^2 <= Ommax^2), start it exactly at K = 0
% by interpolation, and thin the points to an even spacing for plotting.
  ok = Om2 > 0 & K2 >= 0 & Om2 <= (1.1*Ommax)^2;
  i  = find(ok);  Kp = [];  Op = [];
  if isempty(i), return, end
  Kp = sqrt(K2(i));  Op = sqrt(Om2(i));
  for e = [i(1)-1 i(1); i(end)+1 i(end)]'       % neighbours just outside the kept part
    a = e(1);  b = e(2);
    if a >= 1 && a <= numel(K2) && K2(a) < 0 && Om2(a) > 0
      O0 = sqrt(Om2(b) + (Om2(a)-Om2(b))*K2(b)/(K2(b)-K2(a)));
      if b == i(1), Kp = [0 Kp];  Op = [O0 Op];  else, Kp = [Kp 0];  Op = [Op O0];  end
    end
  end
  s    = [0 cumsum(hypot(diff(Kp),diff(Op)))];
  keep = [true diff(floor(s/0.02)) > 0];  keep(end) = true;
  Kp = Kp(keep);  Op = Op(keep);
end
