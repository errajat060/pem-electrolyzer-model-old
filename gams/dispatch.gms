$title Least-cost dispatch of a PEM electrolyzer
* Same model as src/pemwe/dispatch.py.
* Create data.inc first:  python examples/export_gams.py
$if not set DATA $set DATA data.inc
$include %DATA%

VARIABLE cost 'electricity cost (EUR)';
POSITIVE VARIABLES
    power(t)    'electrolyzer power (MW)'
    grid(t)     'grid purchase (MW)'
    h2(t)       'hydrogen (kg per h)';
BINARY VARIABLE on(t) 'running';

grid.up(t) = pmax;

EQUATIONS obj, curve(t,k), maxload(t), minload(t), balance(t), target;

obj..         cost =e= sum(t, price(t)*grid(t));
curve(t,k)..  h2(t) =l= slope(k)*power(t) + intercept(k)*on(t);
maxload(t)..  power(t) =l= pmax*on(t);
minload(t)..  power(t) =g= pmin*on(t);
balance(t)..  power(t) =l= renewable(t) + grid(t);
target..      sum(t, h2(t)) =g= demand;

MODEL dispatch / all /;
OPTION optcr = 1e-6;
SOLVE dispatch USING mip MINIMIZING cost;
abort$(dispatch.modelstat <> 1 and dispatch.modelstat <> 8) 'no solution', dispatch.modelstat;

FILE out / result.txt /;
PUT out; out.nd = 6; out.nw = 20;
PUT cost.l:20:6 /;
PUTCLOSE out;
