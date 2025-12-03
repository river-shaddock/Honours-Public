%% Import data

tcd = readmatrix("data/sensors/2025-05-01T15-44-28_log.csv");
tct = array2table(tcd(:,[1,4:11]),VariableNames= ...
    {'T','TC1','TC2','TC3','TC4','TC5','TC6','TC7','TC8'});
tct.T = seconds(tct.T);


%% Plot
figure(1)
plot(tct,"T",{'TC1','TC2','TC3','TC4','TC5','TC6','TC7','TC8'})
xtickformat('hh:mm')
xlim([hours(0),inf])
legend

%% Average
subset = tct((tct.T>hours(12)) & (tct.T<hours(13)),:);
m = mean(subset);
Y = m{1,2:9};
X = (1:8)';
[f,gof,output] = fit(X,Y','exp1');
resid = output.residuals;
ratio = Y'./(Y'-resid);


figure(2)
plot(f,X,Y)

%% Adjust
resid = output.residuals;

subset2 = tct((tct.T>hours(84)) & (tct.T<hours(90)),:);
m2 = mean(subset2);
Y2 = m2{1,2:9};
Y2adj = Y2./ratio';
[f2,gof2,output2] = fit(X,Y2adj','exp1');

figure(3)
clf
hold on
plot(X,Y2)
plot(f2,X,Y2adj)
hold off


%% Multipoint calibration
times = hours([6,12,20,23,26,30,36,42,60,68,78,84]);
window = hours(1);
damping = 0.5;
model = @(a,b,c,x) a*exp(b*x)+c;
X = (0:7)';
offsets = zeros([8,length(times)]);
offsetspre = zeros([8 length(times)]);
Ys = zeros([8,length(times)]);
i = 2;
lower = [0 -3 0 0];
upper = [100 0 100 0];

alpha = zeros([8 length(times)]);
beta = ones([8 length(times)]);

j = 1;
for T = times
    m = mean(tct((tct.T>T) & (tct.T<T+window),:));
    Y = m{1,2:9}';
    Ys(:,j) = Y;

    % estimate and apply offset
    if j > 1
        offsets(:,j) = alpha(:,j-1) + (beta(:,j-1)-1).*Y;
    else
        offsets(:,j) = alpha(:,j) + (beta(:,j)-1).*Y;
    end
    % disp(alpha(:,j))
    % disp(offsets(:,j))
    Yadj = Y + offsets(:,j);

    % fit temp as exponential
    [f,gof,output] = fit(X,Yadj,'exp2',Lower=lower,Upper=upper);

    % update offset
    offsets(:,j) = offsets(:,j) - damping*output.residuals;

    % estimate alpha and beta
    if j > 3
        for k = 1:8
            [ff,gof,output] = fit(Ys(k,1:j)',offsets(k,1:j)','poly1', ...
                Lower=[0.5 -1], Upper=[2 1]);
            coeff = coeffvalues(ff);
            alpha(k,j) = coeff(2);
            beta(k,j) = coeff(1);
        end
    end


    figure(i)
    clf
    hold on
    plot(X,Y)
    plot(f,X,Yadj)
    hold off
    i = i + 1;
    j = j + 1;
end