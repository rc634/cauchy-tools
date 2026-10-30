#include "BatchParamLoader.hpp"
#include "params.hpp"

#include <fstream>
#include <iostream>

void BatchParamLoader::load(const std::string& dir) {
    m_tried = true;
    m_path  = dir + "/params.dat";
    std::ifstream f(m_path);

    // a batch directory should always have one, but carry on without
    if (!f) return;

    std::string key;
    double val;
    while (f >> key >> val) m_vals[key] = val;

    m_loaded = true;
}

double BatchParamLoader::get(const std::string& key, double fallback) const {
    auto it = m_vals.find(key);
    return (it == m_vals.end()) ? fallback : it->second;
}

void BatchParamLoader::check_grid() const {
    if (!m_loaded) return;

    bool ok = true;
    auto check = [&](const std::string& name, double compiled) {
        double file_val = get(name, compiled);
        if (file_val != compiled) {
            std::cout << "| WARNING " << name << " = " << file_val
                      << " in params.dat, but " << compiled << " compiled in\n";
            ok = false;
        }
    };

    check("nx", Params::NX);
    check("ny", Params::NY);
    check("xL", Params::XL);
    check("xU", Params::XU);
    check("yL", Params::YL);
    check("yU", Params::YU);

    if (!ok)
        std::cout << "| ^ fix params.hpp and rebuild, or coordinates will be wrong\n";
}

void BatchParamLoader::hello() const {
    // silent unless batch mode actually asked for a file
    if (!m_tried) return;

    std::cout << "\n";
    std::cout << "*===================*\n";
    std::cout << "| BatchParamLoader  |\n";
    std::cout << "*===================*\n\n";

    if (!m_loaded) {
        std::cout << "| WARNING no " << m_path << "\n";
        std::cout << "| falling back to the hard coded parameters\n";
        std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ *\n";
        return;
    }

    std::cout << "| Loaded " << m_path << "\n";
    for (const auto& [key, val] : m_vals)
        std::cout << "| " << key << " = " << val << "\n";

    check_grid();

    std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ *\n";
}
