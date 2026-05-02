eta_max = 10;
h_values = [1, 0.5, 0.2, 0.1, 0.05, 0.01, 0.005, 0.001, 0.0005];
tol = 1e-6;
alpha_low = 0;
alpha_high = 0.6;

figure;
hold on;
colors = lines(length(h_values));
legend_labels = strings(1, length(h_values));

% Plots the solution for each step value in h_values
for i = 1:length(h_values)
    h = h_values(i);
    steps = round(eta_max / h) + 1;
    [eta, f, df, ddf, alpha_found] = solve_blasius(h, steps, tol, alpha_low, alpha_high);
    plot(eta, df, 'LineWidth', 1.5, 'Color', colors(i,:));
    legend_labels(i) = sprintf('h = %.4f (\\alpha = %.4f)', h, alpha_found);
end

title('Solving autosimilar Blausius for boundary layer');
xlabel('\eta (normalized for autosimilarity)');
ylabel('f''(\eta) = u/u_e');
legend(legend_labels, 'Location', 'southeast');
grid on;
ylim([0 1.1]);
xlim([0 eta_max]);
hold off;

function [eta, f, df, ddf, alpha] = solve_blasius(h, steps, tol, alpha_low, alpha_high)
    while (alpha_high - alpha_low) > tol
        alpha_mid = (alpha_low + alpha_high) / 2;
        % Setup initial conditions
        f   = zeros(1, steps);
        df  = zeros(1, steps);
        ddf = zeros(1, steps);
        eta = zeros(1, steps);
        ddf(1) = alpha_mid;
        % Euler's method
        for n = 1:(steps-1)
            f(n+1)   = f(n)   + h * df(n);
            df(n+1)  = df(n)  + h * ddf(n);
            ddf(n+1) = ddf(n) + h * -0.5 * f(n) * ddf(n);
            eta(n+1) = eta(n) + h;
        end
        % Narrow the alpha possible values interval
        if df(end) < 1.0
            alpha_low = alpha_mid; 
        else
            alpha_high = alpha_mid; 
        end
    end
    
    alpha = (alpha_low + alpha_high) / 2;
end