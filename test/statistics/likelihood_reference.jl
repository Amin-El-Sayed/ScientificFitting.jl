using Distributions
using ScientificFitting
using LinearAlgebra
using SparseArrays
using SpecialFunctions
using Statistics
using Test

function _poisson_minus2loglik(counts, mu)
    return 2.0 * sum(n -> mu - n * log(mu) + loggamma(n + 1.0), counts)
end

function _poisson_deviance_reference(counts, mu)
    total = 0.0
    for n in counts
        total += n == 0 ? 2.0 * mu : 2.0 * (mu - n + n * log(n / mu))
    end
    return total
end

@testset "Likelihood statistical references" begin
    @testset "Constant Poisson model matches analytic MLE" begin
        x = collect(1.0:8.0)
        counts = Float64[2, 4, 3, 7, 6, 5, 9, 4]
        model(x, p) = fill(p[1], length(x))

        result = fit_poisson_model(model, x, counts; p0=[3.0], bounds=([1e-9], [100.0]))
        muhat = mean(counts)
        expected_cost = _poisson_minus2loglik(counts, muhat)
        expected_gof = _poisson_deviance_reference(counts, muhat)
        ndf = length(counts) - 1

        @test result.converged
        @test result.stats.cost == :poisson_likelihood
        @test isapprox(result.params[1], muhat; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance[1, 1], muhat / length(counts); atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_stderr[1], sqrt(muhat / length(counts)); atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.cost_min, expected_cost; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.minus2loglik_min, expected_cost; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.chi2, expected_gof; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == ndf
        @test isapprox(result.stats.chi2_ndf, expected_gof / ndf; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.pvalue, ccdf(Chisq(ndf), expected_gof); atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.aic, expected_cost + 2.0; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.bic, expected_cost + log(length(counts)); atol=2e-8, rtol=2e-8)

        # An infinite expectation is outside the support (infinite cost); NaN is a model defect.
        @test result.problem.objective([Inf]) == Inf
        @test_throws ArgumentError result.problem.objective([NaN])
        # regression: field-by-field copy dropped the resampler
        refit = ScientificFitting._refit_with_fixed(result, [FixedParameter(1, muhat)])
        @test refit.problem.bootstrap_resampler === result.problem.bootstrap_resampler
    end

    @testset "Poisson goodness of fit includes auxiliary Gaussian data" begin
        x = collect(1.0:6.0)
        counts = Float64[2, 3, 4, 2, 5, 3]
        prior_mean = 5.0
        prior_sigma = 0.8
        model(x, p) = fill(p[1], length(x))

        result = fit_poisson_model(
            model,
            x,
            counts;
            p0=[3.0],
            bounds=([1e-9], [100.0]),
            parameter_priors=(index=1, mean=prior_mean, sigma=prior_sigma),
        )
        muhat = result.params[1]
        expected_gof = _poisson_deviance_reference(counts, muhat) +
                       abs2((muhat - prior_mean) / prior_sigma)
        ndf = length(counts) + 1 - 1

        @test result.converged
        @test isapprox(result.stats.chi2, expected_gof; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == ndf
        @test isapprox(result.stats.chi2_ndf, expected_gof / ndf; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.pvalue, ccdf(Chisq(ndf), expected_gof); atol=2e-8, rtol=2e-8)
    end

    @testset "Poisson goodness of fit includes correlated parameter data" begin
        x = collect(range(-1.0, 1.5; length=7))
        counts = Float64[2, 3, 4, 6, 8, 11, 15]
        constraint_mean = [log(4.5), 0.55]
        constraint_cov = [0.09 0.015; 0.015 0.04]
        model(x, p) = @. exp(p[1] + p[2] * x)

        result = fit_poisson_model(
            model,
            x,
            counts;
            p0=[log(4.0), 0.5],
            parameter_constraints=(
                indices=[1, 2],
                mean=constraint_mean,
                covariance=constraint_cov,
            ),
        )
        expected_counts = model(x, result.params)
        data_gof = sum(zip(counts, expected_counts)) do (n, mu)
            n == 0 ? 2.0 * mu : 2.0 * (mu - n + n * log(n / mu))
        end
        delta = result.params .- constraint_mean
        expected_gof = data_gof + dot(delta, constraint_cov \ delta)
        ndf = length(counts) + length(constraint_mean) - length(result.params)

        @test result.converged
        @test isapprox(result.stats.chi2, expected_gof; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == ndf
        @test isapprox(result.stats.pvalue, ccdf(Chisq(ndf), expected_gof); atol=2e-8, rtol=2e-8)
    end

    @testset "Likelihood constraints receive the complete parameter vector" begin
        result = fit_custom(
            p -> abs2(p[1] - 2.0);
            p0=[0.5, 0.75],
            nobs=4,
            fixed_parameters=2 => 0.75,
            constraints=(ineq=p -> p[1] + p[2] - 1.75,),
        )

        @test result.converged
        @test isapprox(result.params[1], 1.0; atol=2e-6, rtol=2e-6)
        @test result.params[2] == 0.75
        @test result.params[1] + result.params[2] <= 1.75 + 2e-6
    end

    @testset "Unbinned normal location fit matches analytic MLE" begin
        data = Float64[-1.1, -0.4, 0.2, 0.5, 0.9, 1.4]
        sigma = 0.7
        normal_location_pdf(x, p) = exp(-0.5 * abs2((x - p[1]) / sigma)) / (sigma * sqrt(2pi))

        result = fit_unbinned_model(normal_location_pdf, data; p0=[0.0])
        muhat = mean(data)
        expected_cost = length(data) * log(2pi * sigma^2) + sum(abs2, (data .- muhat) ./ sigma)
        expected_cov = sigma^2 / length(data)

        @test result.converged
        @test result.stats.cost == :unbinned_likelihood
        @test isapprox(result.params[1], muhat; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance[1, 1], expected_cov; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_stderr[1], sqrt(expected_cov); atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.cost_min, expected_cost; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.minus2loglik_min, expected_cost; atol=2e-8, rtol=2e-8)
        @test isnan(result.stats.chi2)
        @test isnan(result.stats.chi2_ndf)
        @test isnan(result.stats.pvalue)
        @test isapprox(result.stats.aic, expected_cost + 2.0; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.bic, expected_cost + log(length(data)); atol=2e-8, rtol=2e-8)
    end

    @testset "Constant histogram Poisson model matches analytic MLE" begin
        edges = collect(0.0:1.0:6.0)
        counts = Float64[3, 5, 2, 7, 4, 6]
        expected_counts(edges, p) = fill(p[1], length(edges) - 1)

        result = fit_histogram_model(expected_counts, edges, counts; p0=[4.0], bounds=([1e-9], [100.0]))
        muhat = mean(counts)
        expected_cost = _poisson_minus2loglik(counts, muhat)
        expected_gof = _poisson_deviance_reference(counts, muhat)
        ndf = length(counts) - 1

        @test result.converged
        @test result.stats.cost == :histogram_poisson_likelihood
        @test isapprox(result.params[1], muhat; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance[1, 1], muhat / length(counts); atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.cost_min, expected_cost; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.chi2, expected_gof; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == ndf
        @test isapprox(result.stats.pvalue, ccdf(Chisq(ndf), expected_gof); atol=2e-8, rtol=2e-8)
    end

    @testset "Extended unbinned homogeneous rate matches analytic MLE" begin
        data = Float64[0.1, 0.4, 1.2, 1.8, 2.1, 2.7]
        domain = (0.0, 3.0)
        rate(x, p) = exp(p[1])

        result = fit_extended_unbinned_model(rate, data, domain; p0=[0.0])
        n = length(data)
        length_domain = domain[2] - domain[1]
        lambda_hat = n / length_domain
        expected_param = log(lambda_hat)
        expected_cost = 2.0 * n - 2.0 * n * log(lambda_hat)
        expected_cov = 1.0 / n

        @test result.converged
        @test result.stats.cost == :extended_unbinned_likelihood
        @test isapprox(result.params[1], expected_param; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance[1, 1], expected_cov; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.cost_min, expected_cost; atol=2e-8, rtol=2e-8)
        @test isnan(result.stats.chi2)
        @test isnan(result.stats.pvalue)
        @test isapprox(result.stats.aic, expected_cost + 2.0; atol=2e-8, rtol=2e-8)
        @test isapprox(result.stats.bic, expected_cost + log(n); atol=2e-8, rtol=2e-8)
    end

    @testset "Mapped multi-fit matches stacked weighted least squares" begin
        x1 = collect(range(0.0, 3.0; length=8))
        x2 = collect(range(0.5, 3.5; length=7))
        sigma1 = fill(0.06, length(x1))
        sigma2 = fill(0.08, length(x2))
        y1 = @. 1.8 * x1 + 0.4 + 0.02 * sin(x1)
        y2 = @. 1.8 * x2 - 0.7 + 0.02 * cos(x2)
        local_linear(x, p) = @. p[1] * x + p[2]

        X = vcat(
            hcat(x1, ones(length(x1)), zeros(length(x1))),
            hcat(x2, zeros(length(x2)), ones(length(x2))),
        )
        y = vcat(y1, y2)
        sigma = vcat(sigma1, sigma2)
        w = 1.0 ./ abs2.(sigma)
        fisher = X' * (w .* X)
        rhs = X' * (w .* y)
        params = Symmetric(fisher) \ rhs
        cov = Symmetric(fisher) \ Matrix{Float64}(I, size(fisher))
        residuals = y .- X * params
        chi2 = sum(abs2, residuals ./ sigma)
        ndf = length(y) - length(params)

        result = fit_multi_model(
            [local_linear, local_linear],
            [x1, x2],
            [y1, y2];
            p0=[1.0, 0.0, 0.0],
            sigma_y=[sigma1, sigma2],
            parameter_map=[[1, 2], [1, 3]],
        )

        @test result.converged
        @test result.stats.cost == :multi_chi2
        @test isapprox(result.params, params; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance, cov; atol=2e-7, rtol=2e-7)
        @test isapprox(result.stats.chi2, chi2; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == ndf
        @test isapprox(result.stats.pvalue, ccdf(Chisq(ndf), chi2); atol=2e-8, rtol=2e-8)
    end
end

@testset "Indexed fit with sparse cov_y matches generalized least squares" begin
    x = collect(range(0.0, 3.5; length=8))
    y = @. 0.8 * x - 0.3 + 0.05 * sin(3 * x)
    n = length(x)
    diagonal = collect(range(0.02, 0.09; length=n))
    offdiagonal = fill(0.008, n - 1)
    cov_sparse = spdiagm(-1 => offdiagonal, 0 => diagonal, 1 => offdiagonal)
    cov_dense = Matrix(cov_sparse)
    # The defect only appears when CHOLMOD permutes; make sure this case does.
    @test cholesky(Symmetric(cov_sparse)).p != 1:n

    X = hcat(x, ones(n))
    fisher = X' * (cov_dense \ X)
    params = fisher \ (X' * (cov_dense \ y))
    residuals = y .- X * params
    chi2 = residuals' * (cov_dense \ residuals)
    linear(t, p) = @. p[1] * t + p[2]

    sparse_fit = fit_indexed_model(linear, x, y; p0=[1.0, 0.0], cov_y=cov_sparse, derivatives=:finite)
    dense_fit = fit_indexed_model(linear, x, y; p0=[1.0, 0.0], cov_y=cov_dense, derivatives=:finite)
    dense_ad_fit = fit_indexed_model(linear, x, y; p0=[1.0, 0.0], cov_y=cov_dense)
    for result in (sparse_fit, dense_fit, dense_ad_fit)
        @test result.converged
        @test isapprox(result.params, params; rtol=1e-8)
        @test isapprox(result.stats.chi2, chi2; rtol=1e-8)
    end
    @test_throws ArgumentError fit_indexed_model(linear, x, y; p0=[1.0, 0.0], cov_y=cov_sparse)
end

@testset "Unweighted indexed and multi fits profile one Gaussian scale" begin
    # Without sigma_y/cov_y the common Gaussian scale is profiled at
    # sigma_hat^2 = RSS/n; the reference is ordinary least squares by hand.
    t = collect(1.0:10.0)
    y = [1.1, 2.3, 2.8, 4.2, 5.1, 5.7, 7.3, 7.9, 9.2, 9.8]
    n = length(y)
    line = (s, p) -> p[1] .* s .+ p[2]
    level = (s, p) -> fill(p[1], length(s))
    profiled_minus2loglik(rss, nobs) = nobs * (log(2pi) + log(rss / nobs) + 1)

    X = hcat(t, ones(n))
    beta = (X' * X) \ (X' * y)
    rss = sum(abs2, y .- X * beta)
    stderr = sqrt.(rss / n .* diag(inv(X' * X)))
    cost = profiled_minus2loglik(rss, n)

    @testset "OLS hand formula" begin
        result = fit_indexed_model(line, t, y; p0=[1.0, 0.0])
        @test result.converged
        @test result.stats.cost == :indexed_gaussian_likelihood
        @test isapprox(result.params, beta; rtol=1e-8)
        @test isapprox(result.param_stderr, stderr; rtol=1e-6)
        @test isapprox(result.stats.minus2loglik_min, cost; rtol=1e-9)
        # sigma_hat counts as a third estimated parameter; ndf counts p only.
        @test isapprox(result.stats.aic, cost + 2 * 3; rtol=1e-9)
        @test isapprox(result.stats.bic, cost + log(n) * 3; rtol=1e-9)
        @test result.stats.ndf == n - 2
        @test isnan(result.stats.chi2)
        @test isnan(result.stats.chi2_ndf)
        @test isnan(result.stats.pvalue)
    end

    @testset "Equivalent to the unweighted fit_model Gaussian likelihood" begin
        indexed = fit_indexed_model(line, t, y; p0=[1.0, 0.0])
        gaussian = fit_model(line, t, y; p0=[1.0, 0.0], cost=:gaussian_likelihood)
        @test isapprox(indexed.params, gaussian.params; rtol=1e-6)
        @test isapprox(indexed.param_stderr, gaussian.param_stderr; rtol=1e-6)
        @test isapprox(indexed.stats.minus2loglik_min, gaussian.stats.minus2loglik_min; rtol=1e-6)
        @test isapprox(indexed.stats.aic, gaussian.stats.aic; rtol=1e-6)
        @test isapprox(indexed.stats.bic, gaussian.stats.bic; rtol=1e-6)
    end

    @testset "Model comparison is invariant under a change of unit" begin
        level_rss = sum(abs2, y .- sum(y) / n)
        # AIC_line - AIC_level = n log(RSS_line / RSS_level) + 2 (one extra slope).
        delta_aic = n * log(rss / level_rss) + 2
        fits = map((1.0, 1000.0)) do scale
            (fit_indexed_model(line, t, scale .* y; p0=[1.0, 0.0]),
             fit_indexed_model(level, t, scale .* y; p0=[1.0]))
        end
        for (line_fit, level_fit) in fits
            @test isapprox(line_fit.stats.aic - level_fit.stats.aic, delta_aic; rtol=1e-9)
            @test isnan(line_fit.stats.pvalue)
            @test isnan(level_fit.stats.pvalue)
        end
        @test isapprox(fits[2][1].param_stderr, 1000 .* fits[1][1].param_stderr; rtol=1e-6)
    end

    @testset "All-unweighted multi-fit shares one scale: stacked OLS" begin
        t1 = collect(0.0:1.0:5.0)
        t2 = collect(0.5:1.0:4.5)
        y1 = [0.9, 3.2, 4.8, 7.1, 9.2, 10.8]
        y2 = [2.1, 3.9, 6.2, 7.8, 10.1]
        Xs = vcat(hcat(t1, ones(length(t1))), hcat(t2, ones(length(t2))))
        ys = vcat(y1, y2)
        N = length(ys)
        beta_s = (Xs' * Xs) \ (Xs' * ys)
        rss_s = sum(abs2, ys .- Xs * beta_s)
        cost_s = profiled_minus2loglik(rss_s, N)

        for sigma_y in (nothing, [nothing, nothing])
            result = fit_multi_model([line, line], [t1, t2], [y1, y2]; p0=[1.0, 0.0], sigma_y)
            @test result.converged
            @test result.stats.cost == :multi_gaussian_likelihood
            @test isapprox(result.params, beta_s; rtol=1e-8)
            @test isapprox(result.param_stderr, sqrt.(rss_s / N .* diag(inv(Xs' * Xs))); rtol=1e-6)
            @test isapprox(result.stats.aic, cost_s + 2 * 3; rtol=1e-9)
            @test isapprox(result.stats.bic, cost_s + log(N) * 3; rtol=1e-9)
            @test isnan(result.stats.chi2)
            @test isnan(result.stats.chi2_ndf)
            @test isnan(result.stats.pvalue)
        end
    end

    @testset "Combinations without a common scale are rejected" begin
        prior = ParameterPrior(1, 1.0, 0.1)
        @test_throws ArgumentError fit_indexed_model(line, t, y; p0=[1.0, 0.0], parameter_priors=prior)
        @test_throws ArgumentError fit_indexed_model(line, t, y; p0=[1.0, 0.0],
            parameter_constraints=(indices=[1, 2], mean=[1.0, 0.0], covariance=[0.01 0.0; 0.0 0.01]))
        @test_throws ArgumentError fit_multi_model([line], [t], [y]; p0=[1.0, 0.0], parameter_priors=prior)
        @test_throws ArgumentError fit_multi_model([line, line], [t, t], [y, y];
            p0=[1.0, 0.0], sigma_y=[fill(0.1, n), nothing])
    end
end
