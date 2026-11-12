#include "myMathFunction.h"
#include <stdexcept>

myMathFunction::myMathFunction() : x(0), y(0), z(0), t(0)
{
}

myMathFunction::~myMathFunction() = default;

myMathFunction::myMathFunction(const string& expr_) : myMathFunction()
{
    initialise(expr_);
}

myMathFunction::myMathFunction(const myMathFunction& other)
    : x(other.x), y(other.y), z(other.z), t(other.t)
{
    if (!other.expr.empty()) initialise(other.expr);
}

myMathFunction& myMathFunction::operator=(const myMathFunction& other)
{
    if (this != &other)
    {
        x = other.x; y = other.y; z = other.z; t = other.t;
        if (other.expr.empty())
        {
            expression.release();
            expr.clear();
        }
        else
            initialise(other.expr);
    }
    return *this;
}

void myMathFunction::initialise(const string& expr_)
{
    expr = expr_;
    expression.release();

    exprtk::symbol_table<double> symbol_table;
    exprtk::parser<double> parser;
    symbol_table.add_variable("x", x);
    symbol_table.add_variable("y", y);
    symbol_table.add_variable("z", z);
    symbol_table.add_variable("t", t);
    symbol_table.add_constants();
    expression.register_symbol_table(symbol_table);

    if (!parser.compile(expr, expression))
        throw std::runtime_error("Invalid expression '" + expr + "': " + parser.error());
}

double myMathFunction::getValue(const double x_, const double y_, const double z_, const double t_)
{
    x = x_; y = y_; z = z_; t = t_;
    return expression.value();
}
