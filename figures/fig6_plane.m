addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
% FIG6_PLANE  Fig. 6: net shift s_inf - s_0 of the bump after a width perturbation, from the reduced edge flow in (s,h)
%  (centre s, half-width h) with delay law tau(x,y) = D0[1 + rho (cos x + cos y)/2], D0 = 0.8, rho = 0.9, theta = 0.5.
%  A  polar colour map (angle = s, radius = h); black circle = stationary bumps, h = a.
%  B  zoomed wedge between the two sign changes of the shift (s = 0 and s = pi), six trajectories (an expansion and a contraction at each of three positions, sharing radii)
%     relaxing onto the circle (open circle = start, dot = end); dotted arcs = the two initial radii.
TH=0.5; D0=0.8; k=0.9; a=pi/2-0.5*asin(TH);
tau=@(x,y) D0*(1+k*(cos(x)+cos(y))/2);
function d = rhs(s,h,TH,tau)
  g=1/(1-cos(2*h)); p=g; q=g*cos(2*h);
  tpp=tau(s+h,s+h); tmm=tau(s-h,s-h); tpm=tau(s+h,s-h);
  dM=(1+p*tpp)*(1+p*tmm)-q^2*tpm^2; gh=sin(2*h)-TH;
  d=[g*p*gh*(tmm-tpp)/(2*dM), g*gh*(2+p*(tpp+tmm)-2*q*tpm)/(2*dM)];
end
function z = rk4(z,dt,TH,tau)
  f=@(z) rhs(z(1),z(2),TH,tau);
  a1=f(z); b=f(z+dt/2*a1); c=f(z+dt/2*b); d=f(z+dt*c); z=z+dt/6*(a1+2*b+2*c+d);
end
% background: net shift
ns=120; nh=40; sg=linspace(-pi,pi,ns+1); hg=linspace(0.6,2.0,nh+1);
Z=zeros(nh+1,ns+1);
for i=1:ns+1, for j=1:nh+1, z=[sg(i) hg(j)]; for n=1:300, z=rk4(z,0.1,TH,tau); end, Z(j,i)=z(1)-sg(i); end, end

cm=[linspace(0.15,1,128)' linspace(0.35,1,128)' ones(128,1); ones(128,1) linspace(1,0.3,128)' linspace(1,0.15,128)'];
fig=figure('Position',[100 100 960 377]); tl6=tiledlayout(1,10,'TileSpacing','compact','Padding','compact'); tl6.OuterPosition=[0.005 0.02 0.995 0.93];
% background on a finer grid for the zoom
function Zf = netshift(sg,hg,TH,tau)
  Zf=zeros(numel(hg),numel(sg));
  for i=1:numel(sg), for j=1:numel(hg), z=[sg(i) hg(j)]; for n=1:300, z=rk4(z,0.1,TH,tau); end, Zf(j,i)=z(1)-sg(i); end, end
end
[T,R]=meshgrid(sg,hg);
ax1=nexttile([1 4]); hold on;
surf(ax1,R.*cos(T),R.*sin(T),zeros(size(Z)),Z,'EdgeColor','none','FaceColor','interp'); view(2); axis equal off; axis(ax1,'tight'); clim([-0.1 0.1]); colormap(ax1,cm);
plot3(a*cos(th_()),a*sin(th_()),ones(1,400),'k-','LineWidth',2);
text(ax1,0,1.05,3,'narrowing','HorizontalAlignment','center','VerticalAlignment','middle','FontSize',13,'FontWeight','bold','Color',[0 0 0]);
text(ax1,0,1.45,3,'widening','HorizontalAlignment','center','VerticalAlignment','middle','FontSize',13,'FontWeight','bold','Color',[0 0 0]);
s1=-0.15; s2=pi+0.15; hz1=0.95; hz2=1.85;
tq=linspace(s1,s2,100);  % dashed outline of the region magnified in B
plot3(ax1,[hz1*cos(tq) hz2*cos(fliplr(tq)) hz1*cos(s1)],[hz1*sin(tq) hz2*sin(fliplr(tq)) hz1*sin(s1)],2*ones(1,2*numel(tq)+1),'--','Color',[.2 .2 .2],'LineWidth',1.5);
% zoom
sz=linspace(s1,s2,90); hz=linspace(hz1,hz2,40); Zz=netshift(sz,hz,TH,tau); [Tz,Rz]=meshgrid(sz,hz);
ax2=nexttile([1 6]); hold on;
surf(ax2,Rz.*cos(Tz),Rz.*sin(Tz),zeros(size(Zz)),Zz,'EdgeColor','none','FaceColor','interp'); view(2); axis equal off; axis(ax2,'tight'); clim([-0.1 0.1]); colormap(ax2,cm);
plot3(a*cos(linspace(s1,s2,100)),a*sin(linspace(s1,s2,100)),ones(1,100),'k-','LineWidth',3);
for s0=[0.7 1.57 2.45], for h0=[a+0.45 a-0.45]
  z=[s0 h0]; P=z; for n=1:300, z=rk4(z,0.1,TH,tau); P(end+1,:)=z; end
  plot3(P(:,2).*cos(P(:,1)),P(:,2).*sin(P(:,1)),2*ones(size(P,1),1),'-','Color',[.1 .1 .1],'LineWidth',2.2);
  plot3(h0*cos(s0),h0*sin(s0),3,'o','MarkerSize',8,'MarkerFaceColor','w','MarkerEdgeColor',[.86 .15 .15],'LineWidth',2);
  plot3(P(end,2)*cos(P(end,1)),P(end,2)*sin(P(end,1)),3,'k.','MarkerSize',18);
end, end
for h0=[a+0.45 a-0.45], tq=linspace(s1,s2,100); plot3(h0*cos(tq),h0*sin(tq),1.5*ones(size(tq)),':','Color',[.3 .3 .3],'LineWidth',1); end
% cartoon in the empty centre of B: a widened and a narrowed bump start at the same position and drift in opposite directions
% (clockwise = blue, counter-clockwise = red at the top of the ring); dashed = final profile
bump=@(xc,hw,H,yb) deal(xc+linspace(-hw,hw,60), yb+H*cos(pi*linspace(-hw,hw,60)/(2*hw)));
yb=0.30; H=0.20; hwW=0.30; hwN=0.15; dsh=0.45; cb_=[.15 .35 .85]; cr_=[.86 .15 .15]; z4=4*ones(1,60);
[x,y]=bump(0,hwW,H,yb);      plot3(ax2,x,y,z4,'-','Color',cb_,'LineWidth',2.8);
[x,y]=bump(0,hwN,H,yb);      plot3(ax2,x,y,z4,'-','Color',cr_,'LineWidth',2.8);
[x,y]=bump(+dsh,hwW,H,yb);   plot3(ax2,x,y,z4,'--','Color',cb_,'LineWidth',1.8);
[x,y]=bump(-dsh,hwN,H,yb);   plot3(ax2,x,y,z4,'--','Color',cr_,'LineWidth',1.8);
plot3(ax2,[-0.72 0.72],[yb yb],[4 4],'-','Color',[.65 .65 .65],'LineWidth',1);
quiver3(ax2,0.06,yb-0.09,4,0.30,0,0,0,'Color',cb_,'LineWidth',2.5,'MaxHeadSize',1.2);
quiver3(ax2,-0.06,yb-0.09,4,-0.30,0,0,0,'Color',cr_,'LineWidth',2.5,'MaxHeadSize',1.2);
text(ax2,0.46,yb-0.17,'widened','HorizontalAlignment','center','VerticalAlignment','top','FontSize',14,'Color',cb_*0.8);
text(ax2,-0.46,yb-0.17,'narrowed','HorizontalAlignment','center','VerticalAlignment','top','FontSize',14,'Color',cr_*0.8);
cb=colorbar(ax2); cb.Layout.Tile='east'; cb.Label.String='net shift $\phi_\infty$'; cb.Label.Interpreter='latex'; cb.Label.FontSize=18; cb.FontSize=15;
LP={}; LS={};
drawnow; p1=ax1.Position; p2=ax2.Position; yT=0.925; hT=0.07;
for q={{ax1,'A','Net shift map'},{ax2,'B','Drift trajectories'}}
    ap=q{1}{1}.Position;
    LP{end+1}=[ap(1)-0.005 0.995];  LS{end+1}=q{1}{2};
    annotation(fig,'textbox',[ap(1) yT ap(3) hT],'String',q{1}{3},'FontSize',19,'FontWeight','bold','EdgeColor','none','VerticalAlignment','middle','HorizontalAlignment','center','Margin',0);
end
set(findall(fig,'Type','axes'),'TickLabelInterpreter','latex'); set(findall(fig,'Type','colorbar'),'TickLabelInterpreter','latex');
scale_fonts(fig, 19, 0.85);
for i=1:numel(LP), panel_letter(fig, LP{i}, LS{i}, 16, 0.85, 0, 0.014); end
exportgraphics(fig,'fig6_plane.png','Resolution',200); exportgraphics(fig,'fig6_plane.pdf','ContentType','image','Resolution',300,'Padding','tight');
function t=th_(), t=linspace(-pi,pi,400); end
