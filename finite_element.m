clc ; clear;
close all;
format long;

[data ,elements , nodes , support ,nodes_linear_load, no_node , no_elements]=Input('meshing_elements.xlsx'); %MB

ndof = 2*no_node;
rr = 0;
rest = zeros(1 , size(support,1));

for j=1:size(support,1)
    if support(j,2)==1
        rr = rr+1;
        rest(rr) = 2*support(j,1)-1;
    end
    if support(j,3) ==1
        rr = rr+1;
        rest(rr) = 2*support(j,1);
    end
end
free = 1:ndof;
freerow  = setdiff(free,rest);
freecol = freerow;

% v = 0,25 and E = 2.1e6:

D = [ 1 , 0.25 , 0
      0.25 , 1 , 0
      0 ,   0  , (1-0.25)/2
    ];
D = 2.1e6/(1-0.25^2) *D;



%%

k_total = zeros(ndof,ndof);
  
for i = 1: no_elements
    n1 = elements(i, 2);
    n2 = elements(i , 3);
    n3 = elements(i , 4);
    x1 = nodes(n1 , 2);
    y1 = nodes(n1 , 3);
    x2 = nodes(n2 , 2);
    y2 = nodes(n2 , 3);
    x3 = nodes(n3 , 2);
    y3 = nodes(n3 , 3);

    betta1 = y3 - y2;
    betta2 = y3 - y1;
    betta3 = y2 - y1;
    
    gamma1 = x3 - x2;
    gamma2 = x3 - x1;
    gamma3 = x2 - x1;
    
    A = 0.5*(x1*(y2 -y3 ) + x2*(y3-y1) + x3*(y1 - y2));

    B = 1/(2*A) *[betta1 ,  0     , betta2 ,    0   ,  betta3,    0
                     0   ,  gamma1,  0     , gamma2 ,   0    , gamma3
                  gamma1 , betta1 , gamma2 , betta2 , gamma3 ,  betta3 
                    ];
     k_element = B'*D*B;

     scrt = [2*n1-1 , 2*n1 , 2*n2-1 , 2*n2 , 2*n3-1 , 2*n3];
     k_total(scrt , scrt) = k_total(scrt , scrt) + k_element ;
     
end

%%
% force vector:
Force_linear = force_creator_integral(nodes_linear_load , nodes , elements , ndof); % or Force_creator(data , ndof) :(static distiribiution)!

%remove unkown force:
Force_linear = Force_linear(freecol , 1);

%remove rows and col of k:
kp =0.1* k_total(freerow , freerow);
%%
%finding u vector for linear load :

u_linearload = gaussJordan(kp , Force_linear);
disp("linear load:")
disp(u_linearload);



%%
%finding u vector for point load:
Force_point = zeros(size(freerow , 2) , 1);

%the point load is in y and on 1st node.
Force_point(2 , 1) = 1500; 

u_pointload = gaussJordan(kp , Force_point);
disp("point load:")
disp(u_pointload);





%%
%deflection of every points:
x = input('enter x:');
y = input('enter y:');


point = [x , y];

elements_index = findelementcontainingpoint(nodes , elements , point);

n1 = elements(elements_index, 2);
n2 = elements(elements_index , 3);
n3 = elements(elements_index , 4);
x1 = nodes(n1 , 2);
y1 = nodes(n1 , 3);
x2 = nodes(n2 , 2);
y2 = nodes(n2 , 3);
x3 = nodes(n3 , 2);
y3 = nodes(n3 , 3);
betta1 = y3 - y2;
betta2 = y3 - y1;
betta3 = y2 - y1;
gamma1 = x3 - x2;
gamma2 = x3 - x1;
gamma3 = x2 - x1;
alpha1 = x2*y3 - y2*x3 ;
alpha2 = x1*y3 - y1*x3 ;
alpha3 = x1*y2 - y1*x2 ;
A = 0.5*(x1*(y2 -y3 ) + x2*(y3-y1) + x3*(y1 - y2));

N1 = @(x , y) 0.5/A *(alpha1 + betta1*x +gamma1*y);
N2 = @(x , y) 0.5/A *(alpha2 + betta2*x +gamma2*y);
N3 = @(x , y) 0.5/A *(alpha3 + betta3*x +gamma3*y);


u1 = u_linearload(2*n1 - 1);
u2 = u_linearload(2*n2 - 1);
u3 = u_linearload(2*n3 - 1);

v1 = u_linearload(2*n1);
v2 = u_linearload(2*n2);
v3 = u_linearload(2*n3);

u_point = N1(x , y)*u1 +N2(x , y)*u2 + N3(x , y)*u3;
v_point = N1(x , y)*v1 +N2(x , y)*v2 + N3(x , y)*v3;
disp('deflection of given point:');
disp('u:');
disp(u_point);
disp('v:');
disp(v_point);
%%
%force(no resi) creator function:

function Force = force_creator(data , ndof)

nodes_linear_load = table2array(data(: , {'linear_nodes'}));
nodes_linear_load = nodes_linear_load(1:11,:);%MB

N_intervals = size(nodes_linear_load , 1) -1;
L = 5 /N_intervals;%MB
p = 0 ;
for i =1: size(nodes_linear_load , 1)
    
    nodes_linear_load(i , 2) = p   ;
    p = p + 1500 *(1/N_intervals);
end


nodes_linear_load(: , 3) = 0;

for i = 1:N_intervals
    f1 = nodes_linear_load(i , 2);
    f2 = nodes_linear_load(i+1 , 2);
    F2 = f1*L/2 +(f2 - f1)*L/3; %moment equation in f1
    F1 = f1*L + (f2 - f1)*L/2 - F2; % balance equation 

    nodes_linear_load (i , 3) = nodes_linear_load( i , 3) + F1; 
    nodes_linear_load (i+1 , 3) = nodes_linear_load( i+1 , 3) + F2; 
end
%node_linear_load :matrix that has node number  and p and F (point load)
Force = zeros(ndof , 1);
scrt_force = zeros(1 , size(nodes_linear_load , 1));

%finding the ndof that has force on it
for i = 1:size(nodes_linear_load  , 1)
    scrt_force(1 , i ) = nodes_linear_load(i , 1) *2; %only on y we have force
end

Force(scrt_force , 1) = nodes_linear_load(: , 3) * - 1;


end

%%
% gaussjordan elimination :
function X = gaussJordan(A, B)
    % combine A and B into the Aug
    [rows, cols] = size(A);
    Aug = [A, B];

    for i = 1:rows
        % make the diagonal element 1
        Aug(i, :) = Aug(i, :) / Aug(i, i);

        % make the off-diagonal elements 0
        for j = 1:rows
            if i ~= j
                Aug(j, :) = Aug(j, :) - Aug(j, i) * Aug(i, :);
            end
        end
    end

    X = Aug(:, cols + 1);
end

%%
%input function:
function [data ,elements , nodes , support ,nodes_linear_load, no_node , no_elements] = Input(file_name)
data = readtable(file_name );

elements = table2array(data(:, {'Element_ID', 'Node1', 'Node2', 'Node3'}));
nodes = table2array(data(:, {'Index', 'X', 'Y'}));

%support nodes:
support = table2array(data(:, {'node_number', 'x_resistance' , 'y_resistance'}));

nodes_linear_load = table2array(data(: , {'linear_nodes' , 'loaded_element'}));

for i = 1:size(nodes_linear_load , 1)
    if num2str(nodes_linear_load(i , 1)) =="NaN"
        nodes_linear_load = nodes_linear_load(1:i-1 ,:);
        break
    end
end

for i = 1:size(nodes , 1)
    if num2str(nodes(i , 1)) =="NaN"
        nodes = nodes(1:i-1 ,:);
        break
    end
end

for i = 1:size(support , 1)
    if num2str(support(i , 1)) =="NaN"
        support = support(1:i-1 ,:);
        break
    end
end

for i = 1:size(elements , 1)
    if num2str(elements(i , 1)) =="NaN"
        elements = elements(1:i-1 ,:);
        break
    end
end

no_node = size(nodes,1);
no_elements = size(elements , 1);



end

%%
%finding f by integrition
function force = force_creator_integral(nodes_linear_load , nodes , elements , ndof)
    
    no_elements_loaded = size(nodes_linear_load , 1) - 1 ; %MB(meshing based)
    L = 5/no_elements_loaded;  %MB(meshing based)
    force = zeros(ndof , 1);
    for i = 1:no_elements_loaded
        f = zeros(6,1);
        element = nodes_linear_load(i , 2);
        n1 = elements(element ,2 );
        n2 = elements(element ,3 );
        n3 = elements(element ,4 );
        x1 = nodes(n1 , 2);
        y1 = nodes(n1 , 3);
        x2 = nodes(n2 , 2);
        y2 = nodes(n2 , 3);
        x3 = nodes(n3 , 2 );
        y3 = nodes(n3 , 3);
        betta1 = y3 - y2;
        betta2 = y3 - y1;
        betta3 = y2 - y1;
    
        gamma1 = x3 - x2;
        gamma2 = x3 - x1;
        gamma3 = x2 - x1;
        
        alpha1 = x2*y3 - y2*x3;
        alpha2 = x1*y3 - y1*x3;
        alpha3 = x1*y2 - y1*x2;

        q = @(x) 300.16869*x + 463.57441; %based on load (can develope a function ,get two points and give q) %MB(meshing based)

        N1 = @(x) alpha1 + betta1*x + gamma1*y1;
        N2 = @(x) alpha2 + betta2*x + gamma2*y2;
        N3 = @(x) alpha3 + betta3*x + gamma3*y3; %beased on geometriy the load is not on N3!.


        qN1 = @(x) N1(x) .* q(x);
        qN2 = @(x) N2(x) .* q(x);

        b = -3.45351;%MB
        a = b - L;%MB


        f(1,1) = gaussLegendre2Points(qN1 , a , b );
        f(3,1) = gaussLegendre2Points(qN2 , a , b );

        b = b - L;
        a = a - L;

        scrt = [2*n1-1 , 2*n1 , 2*n2-1 , 2*n2 , 2*n3-1 , 2*n3];
        force(scrt , 1) = force(scrt , 1)+ f;

    end
end

%%
%integriation gausslegender 2 points :
function I = gaussLegendre2Points(f, a, b)
    % f: function to be integrated
    % a, b: limits of integration

    % gauss-Legendre 2-point weights and nodes
    x = [-1/sqrt(3), 1/sqrt(3)]; % nodes
    w = [1, 1]; % weights

    % transforming nodes to the interval [a, b]
    t = ((b - a) / 2) * x + (b + a) / 2;

    % computing the integral
    I = (b - a) / 2 * sum(w .* f(t));
end

%%
%function that gives the input point is in wich elements:
function elementIndex = findelementcontainingpoint(nodes, elements, point)
    point_x = point(1);
    point_y = point(2);
    elementIndex = -1; % initialize with -1 that means point not found.

    for i = 1:size(elements, 1)
        vx = nodes(elements(i, 2:4), 2);
        vy = nodes(elements(i, 2:4), 3);

        % check if the point is inside the current triangle.
        if inpolygon(point_x, point_y, vx, vy)
            elementIndex = i;
            return;
        end
    end
end



