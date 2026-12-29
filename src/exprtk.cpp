#include <exprtk.hpp>

#include <cstdio>
#include <cstdlib>
#include <memory>

/// Step of the five-point derivative stencil that balances its O(h^4) truncation error against the roundoff of the values divided by h.
static constexpr double DERIVATIVE_STEP = 1e-4;

struct Expression {
    exprtk::expression<double> expression;
    exprtk::symbol_table<double>  symbols;
    std::vector<double> vars; double time;
};

/// Reports the in-flight C++ exception and aborts so that no exception ever unwinds through the calling Zig frames.
[[noreturn]] static void abort_on_exception(const char *name) noexcept {
    try { throw; } catch (const std::exception &err) {
        std::fprintf(stderr, "\nEXPRTK ROUTINE '%s' FAILED WITH '%s' EXCEPTION\n", name, err.what());
    }

    catch (...) {
        std::fprintf(stderr, "\nEXPRTK ROUTINE '%s' FAILED WITH AN UNKNOWN EXCEPTION\n", name);
    }

    std::abort();
}

extern "C" {
    /// Initializes a mathematical expression parser with variable symbols and compilation.
    Expression* exprtk_init(const char* str, size_t len, size_t nvar) try {
        auto expr = std::make_unique<Expression>(); expr->vars.resize(nvar);

        for (size_t i = 1; i <= nvar; ++i) {
            expr->symbols.add_variable("r" + std::to_string(i), expr->vars.at(i - 1));
        }

        expr->symbols.add_variable("t", expr->time); expr->symbols.add_constants();

        expr->expression.register_symbol_table(expr->symbols);

        if (!exprtk::parser<double>().compile(std::string(str, len), expr->expression)) return nullptr;

        return expr.release();
    }

    catch (...) {
        return nullptr;
    }

    /// Releases resources and memory associated with a compiled mathematical expression.
    void exprtk_deinit(Expression* expr) {
        if (!expr) return; delete expr;
    }

    /// Evaluates the compiled expression value at given coordinate variables and time.
    double exprtk_evaluate_d0(Expression* expr, const double* vars, double time) try {
        if (!expr) return 0;

        std::copy(vars, vars + expr->vars.size(), expr->vars.begin());

        expr->time = time;

        return expr->expression.value();
    } catch (...) { abort_on_exception(__func__); }

    /// Evaluates the first derivative of the expression with respect to variable index or time.
    double exprtk_evaluate_d1(Expression* expr, const double* vars, double time, size_t idx) try {
        if (!expr) return 0;

        if (idx > expr->vars.size()) {
            std::fprintf(stderr, "\nEXPRTK DERIVATIVE INDEX %zu EXCEEDS THE VARIABLE COUNT OF THE EXPRESSION\n", idx); std::abort();
        }

        std::copy(vars, vars + expr->vars.size(), expr->vars.begin());

        expr->time = time;

        if (idx == expr->vars.size()) {
            return exprtk::derivative(expr->expression, expr->time, DERIVATIVE_STEP);
        }

        return exprtk::derivative(expr->expression, expr->vars[idx], DERIVATIVE_STEP);
    } catch (...) { abort_on_exception(__func__); }

    /// Returns the number of coordinate variables bound to the expression.
    size_t exprtk_nvar(Expression* expr) {
        if (!expr) return 0; return expr->vars.size();
    }
}
