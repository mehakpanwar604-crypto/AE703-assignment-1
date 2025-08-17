
%%   ASSIGNMENT 1 - AE703 
% Submitted By : Mehak Panwar , 
% Roll number: 251010025 , 
% MTech, ATTS

%==============================
% Problem (i): f(x) = x^3 - 1/2
%==============================


f1=@(x) x.^3 - 0.5;
df1 = @(x) 3*x.^2;

%=======================================
% Problem (ii): f(x) = log10(x) - x + 3
%=======================================

f2 =@(x) log10(x) - x + 3;
df2 =@(x) 1/(x*log(10)) - 1;


tol=1e-10;
max_iter=50;
%%============================ NEWTON RAPHSON METHOD==========================

function[nr_root,iter, nr_table] = newton_raphson(f, df, x0, tol, max_iter)
nr_table=[];
x=x0;
for k = 1:max_iter
    fx=f(x);
    dfx = df(x);
    if dfx==0
        error ("Derivative is zero.")
    end
    x_new=x-fx/dfx;
    nr_table(end+1,:)=[k,x,fx,x_new];
    if abs(x_new-x)<tol
        break;
    end
    x=x_new;
 

end
nr_root=x_new;
iter=k;
end

% Solution 

%==============================
% Problem (i): f(x) = x^3 - 1/2
%==============================
[root_nr1,iter1, table_nr1] = newton_raphson(f1, df1, 1, tol, max_iter)
%=======================================
% Problem (ii): f(x) = log10(x) - x + 3
%=======================================
[root_nr2, iter2,table_nr2] = newton_raphson(f2, df2, 0.25, tol, max_iter)

%%======================(b) Muller Method ==============================
function[mu_root,iter,mu_table]=muller(f,x0,x1,x2,tol,max_iter)
mu_table=[];


for k=1:max_iter;
    fx0=f(x0);
    fx1=f(x1);
    fx2 = f(x2);
    
    h2=x2-x1;
    h1=x1-x0;
    lambda2 = h2/h1;
    delta2 = 1+lambda2;
    g2=((lambda2).^2 )*f(x0)-((delta2).^2)*f(x1)+(lambda2+delta2)*f(x2);
    c2= lambda2 * (lambda2*f(x0))- delta2 * f(x1) + f(x2);
    D = sqrt(g2.^2 - 4 * delta2 * c2 * f(x2))  ;  
    if abs(g2 + D) > abs(g2 - D);
        denom = g2 + D;
    else
        denom = g2 - D;
    if denom==0
        error('Division by zero in Muller method');
    end
    end
    lambda3 = - (2*delta2 * f(x2))/denom;
    x3 = x2 + (x2-x1)*lambda3 ;
    h=x3-x2;
    mu_table(end+1,:)=[k+1, x2, fx2, x3];
    if abs(h) < tol
        mu_root=x3;
        iter=k;
        return;
    end
    % Shift points for next iteration
    x0 = x1;
    x1 = x2;
    x2 = x3;
end
mu_root = x3;
iter = max_iter;
end

%Solution

%==============================
% Problem (i): f(x) = x^3 - 1/2
%==============================
[mu_root1, iter1, table_mu1] = muller(f1, 0, 1, 0.5, tol, max_iter)
%=======================================
% Problem (ii): f(x) = log10(x) - x + 3
%=======================================
[mu_root2, iter2, table_mu2] = muller(f2, 0.25, 0.5, 1, tol, max_iter)


%%==================(c) SIXTH ORDER DERIVATIVE METHOD============

function[s6_root,iter,s6_table]=sixth_order(f,df,x0,tol,max_iter);
s6_table=[];
x=x0;
for k=1:max_iter
    fx = f(x);
    dfx = df(x);
    if dfx == 0
        raise ZeroDivisionError("Derivative is zero.")

    end
    % Step 1: w_n
    w = x - fx/dfx;

    % Step 2: z_n
    fw = f(w);
    z = w - (fw/dfx) * (fx/(fx - fw));

    % Step 3: x_{n+1}
    fz = f(z);
    x_new = z - (fz/dfx) * (fx/(fx - fw));

    h=x_new-x;
    s6_table(end+1,:)=[k+1, x, fx, x_new];
    if abs(h) < tol
       s6_root = x_new;
       iter = k;
       return;
    end
    x = x_new;
end
s6_root = x_new;
iter = max_iter;
end
%==============================
% Problem (i): f(x) = x^3 - 1/2
%==============================
[s6_root1, iter1, table_s61] = sixth_order(f1, df1, 1, tol, max_iter)

%=======================================
% Problem (ii): f(x) = log10(x) - x + 3
%=======================================
[s6_root2, iter2, table_s62] = sixth_order(f2, df2, 0.25, tol, max_iter)

%====================Convergence Plots================================


methods = {'Newton-Raphson','Müller','Sixth-order'};

% ===============================
% Problem (i)
% ===============================
figure;
semilogy(table_nr1(:,1), abs(table_nr1(:,3)),'-ob','LineWidth',1.5); hold on;
semilogy(table_mu1(:,1), abs(table_mu1(:,3)),'-sr','LineWidth',1.5);
semilogy(table_s61(:,1), abs(table_s61(:,3)),'-^g','LineWidth',1.5);
legend(methods,'Location','northeast');
xlabel('Iteration'); ylabel('|f(x)|');
title('Convergence - Problem (i)');
grid on;

% ===============================
% Problem (ii)
% ===============================
figure;
semilogy(table_nr2(:,1), abs(table_nr2(:,3)),'-ob','LineWidth',1.5); hold on;
semilogy(table_mu2(:,1), abs(table_mu2(:,3)),'-sr','LineWidth',1.5);
semilogy(table_s62(:,1), abs(table_s62(:,3)),'-^g','LineWidth',1.5);
legend(methods,'Location','northeast');
xlabel('Iteration'); ylabel('|f(x)|');
title('Convergence - Problem (ii)');
grid on;
