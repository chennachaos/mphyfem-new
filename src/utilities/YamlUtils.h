#pragma once

#include <yaml-cpp/yaml.h>

#include <optional>
#include <stdexcept>
#include <string>


namespace YamlUtils
{

// ============================================================
// Required value
//
// Throws if the key does not exist.
//
// Example:
//   double rho = required<double>(node, "rho");
// ============================================================

template<typename T>
T required(
    const YAML::Node& node,
    const std::string& key)
{
    if (!node[key])
    {
        throw std::runtime_error("Missing required parameter '" + key + "'");
    }

    try
    {
        return node[key].as<T>();
    }
    catch (const YAML::Exception& e)
    {
        throw std::runtime_error("Invalid value for parameter '" + key + "': " + e.what()
        );
    }
}


// ============================================================
// Optional value
//
// Returns std::nullopt if the key does not exist.
//
// Example:
//   auto tf = optional<int>(node, "time_function");
//
//   if (tf)
//       std::cout << *tf;
// ============================================================

template<typename T>
std::optional<T> optional(
    const YAML::Node& node,
    const std::string& key)
{
    if (!node[key])
    {
        return std::nullopt;
    }

    try
    {
        return node[key].as<T>();
    }
    catch (const YAML::Exception& e)
    {
        throw std::runtime_error("Invalid value for parameter '" + key + "': " + e.what());
    }
}


// ============================================================
// Value with default
//
// Returns defaultValue if the key does not exist.
//
// Example:
//   int maxIter = getOrDefault<int>(
//       node, "maximum_iterations", 10);
// ============================================================

template<typename T>
T getOrDefault(
    const YAML::Node& node,
    const std::string& key,
    const T& defaultValue)
{
    if (!node[key])
    {
        return defaultValue;
    }

    try
    {
        return node[key].as<T>();
    }
    catch (const YAML::Exception& e)
    {
        throw std::runtime_error("Invalid value for parameter '" + key + "': " + e.what());
    }
}

} // namespace YamlUtils

