// Démos de distmesh organisées dans le widget des démos graphiques de nsp
//   Copyright (C) 2004-2012 Per-Olof Persson. See COPYRIGHT.TXT for details.
// Usage : exec('demo_distmesh.sce')
// Chaque démo est une fonction ; son code est affiché dans le widget
// et exécuté par double clic sur sa ligne.

exec('NSP/demos3/graphics/main_graphic.sci');

function fstats(p,t)
  fprintf('%d nodes, %d elements, min quality %.2f\n', ...
	  size(p,1), size(t,1), min(simpqual(p,t)));
endfunction

// ---------------------------------------------------------------
// maillages 2d
// ---------------------------------------------------------------

function demo_dm2d_1()
  // Uniform Mesh on Unit Circle
  function y=fd(p)
    y=sqrt(sum(p .^ 2, 2)) - 1;
  endfunction
  [p,t] = distmesh2d(fd, huniform, 0.2, [-1,-1;1,1], []);
  fstats(p, t);
endfunction

function demo_dm2d_2()
  // Rectangle with circular hole, refined at circle boundary
  function y=fd(p)
    y=ddiff(drectangle(p, -1, 1, -1, 1), dcircle(p, 0, 0, 0.5));
  endfunction
  function y=fh(p)
    y=0.05 + 0.3 * dcircle(p, 0, 0, 0.5);
  endfunction
  [p,t] = distmesh2d(fd, fh, 0.05, [-1,-1;1,1], [-1,-1;-1,1;1,-1;1,1]);
  fstats(p, t);
endfunction

function demo_dm2d_3()
  // Polygon
  pv = [-0.4,-0.5;0.4,-0.2;0.4,-0.7;1.5,-0.4;0.9,0.1;
	1.6,0.8;0.5,0.5;0.2,1;0.1,0.4;-0.7,0.7;-0.4,-0.5];
  [p,t] = distmesh2d(dpoly, huniform, 0.1, [-1,-1;2,1], pv, pv);
  fstats(p, t);
endfunction

function demo_dm2d_4()
  // Ellipse
  function y=fd(p)
    y=p(:, 1) .^ 2 / 2 ^ 2 + p(:, 2) .^ 2 / 1 ^ 2 - 1;
  endfunction
  [p,t] = distmesh2d(fd, huniform, 0.2, [-2,-1;2,1], []);
  fstats(p, t);
endfunction

function demo_dm2d_5()
  // Square, with size function point and line sources
  function y=fd(p)
    y=drectangle(p, 0, 1, 0, 1);
  endfunction
  function y=fh(p)
    y=min(min(0.01 + 0.3 * abs(dcircle(p, 0, 0, 0)), ...
	      0.025 + 0.3 * abs(dpoly(p, [0.3,0.7;0.7,0.5]))), 0.15);
  endfunction
  [p,t] = distmesh2d(fd, fh, 0.01, [0,0;1,1], [0,0;1,0;0,1;1,1]);
  fstats(p, t);
endfunction

function demo_dm2d_6()
  // NACA0012 airfoil
  hlead = 0.01;htrail = 0.04;hmax = 2;circx = 2;circr = 4;
  a = .12 / .2 * [0.2969,-0.1260,-0.3516,0.2843,-0.1036];
  function y=polyval(p,x)
    P=m2p(p($:-1:1));
    y=horner(P,x);
    y=y{1};
  endfunction
  function y=fd(p)
    y=ddiff(dcircle(p, circx, 0, circr), ...
	    (abs(p(:, 2)) - polyval([a((5 : -1 : 2)), 0], p(:, 1))) .^ 2 - ...
	    a(1) ^ 2 * p(:, 1));
  endfunction
  function y=fh(p)
    y=min(min(hlead + 0.3 * dcircle(p, 0, 0, 0), ...
	      htrail + 0.3 * dcircle(p, 1, 0, 0)), hmax);
  endfunction
  fixx = 1 - htrail * cumsum(1.3 .^ ((0 : 4))');
  fixy = a(1) * sqrt(fixx) + polyval([a((5 : -1 : 2)),0], fixx);
  fix = [[circx + [-1,1,0,0] * circr;0,0,circr * [-1,1]]';0,0;1,0;fixx, ...
	 fixy;fixx,-fixy];
  box = [circx - circr,-circr;circx + circr,circr];
  h0 = min([hlead,htrail,hmax]);
  [p,t] = distmesh2d(fd, fh, h0, box, fix);
  fstats(p, t);
endfunction

// ---------------------------------------------------------------
// maillages de surfaces
// ---------------------------------------------------------------

function demo_dmsurf_1()
  // Uniform Mesh on Unit Sphere
  function y=fd(p); y=dsphere(p,0,0,0,1);endfunction
  [p,t]=distmeshsurface(fd,huniform,0.2,1.1*[-1,-1,-1;1,1,1]);
endfunction

function demo_dmsurf_2()
  // Graded Mesh on Unit Sphere
  function y=fd(p); y=dsphere(p,0,0,0,1);endfunction
  function y=fh(p); y=0.05+0.5*dsphere(p,0,0,1,0);endfunction
  [p,t]=distmeshsurface(fd,fh,0.15,1.1*[-1,-1,-1;1,1,1]);
endfunction

function demo_dmsurf_3()
  // Uniform Mesh on Torus
  function y=fd(p)
    y=(sum(p.^2,2)+.8^2-.2^2).^2-4*.8^2*(p(:,1).^2+p(:,2).^2);
  endfunction
  [p,t]=distmeshsurface(fd,huniform,0.1,[-1.1,-1.1,-.25;1.1,1.1,.25]);
endfunction

function demo_dmsurf_4()
  // Uniform Mesh on Ellipsoid
  function y=fd(p)
    y=p(:,1).^2/4+p(:,2).^2/1+p(:,3).^2/1.5^2-1;
  endfunction
  [p,t]=distmeshsurface(fd,huniform,0.2,[-2.1,-1.1,-1.6; 2.1,1.1,1.6]);
endfunction

function demo_dmsurf_5()
  // Uniform Mesh on Truncated Ellipsoid
  function y=fd(p)
    z1= p(:,1) >=0.5;
    y=p(:,1).^2/4+p(:,2).^2/1+p(:,3).^2/1.5^2-1;
    y(find(~z1))= %inf;
  endfunction
  [p,t]=distmeshsurface(fd,huniform,0.2,[-2.1,-1.1,-1.6; 2.1,1.1,1.6]);
  xclear();trisurf(t([1:700,1500:$],:),p);
endfunction

function demo_dmsurf_6()
  // Uniform Mesh on Hyperboloid
  function y=fd(p)
    z1= p(:,1) <= 4 && p(:,2) <= 4 && p(:,3) <= 4;
    z2= p(:,1) >= -4 && p(:,2) >= -4 && p(:,3) >= -4;
    y=p(:,1).^2 - p(:,2).^2+p(:,3).^2 -2 ;
    y(find( ~z1 || ~z2 ))= %inf;
  endfunction
  [p,t]=distmeshsurface(fd,huniform,0.4,5*[-1,-1,-1;1,1,1]);
endfunction

// ---------------------------------------------------------------
// liste pour le widget : list(titre, "not-used", nom de la fonction)
// ---------------------------------------------------------------

dm_2d = list(list("Unit circle, uniform",              "not-used", "demo_dm2d_1"),
	     list("Rectangle with circular hole (~15 s)", "not-used", "demo_dm2d_2"),
	     list("Polygon",                           "not-used", "demo_dm2d_3"),
	     list("Ellipse",                           "not-used", "demo_dm2d_4"),
	     list("Square, point and line sources (lent, ~1 min)", "not-used", "demo_dm2d_5"),
	     list("NACA0012 airfoil (très lent, ~8 min)", "not-used", "demo_dm2d_6"));

dm_surf = list(list("Unit sphere, uniform (lent, ~45 s)", "not-used", "demo_dmsurf_1"),
	       list("Unit sphere, graded (lent)", "not-used", "demo_dmsurf_2"),
	       list("Torus (lent)", "not-used", "demo_dmsurf_3"),
	       list("Ellipsoid (lent)", "not-used", "demo_dmsurf_4"),
	       list("Truncated ellipsoid (lent)", "not-used", "demo_dmsurf_5"),
	       list("Hyperboloid (lent)", "not-used", "demo_dmsurf_6"));

dm_all = list(list("distmesh2d",       "", "", dm_2d),
	      list("distmeshsurface",  "", "", dm_surf));

graphics_demo_in_gtk(dm_all, %f);
