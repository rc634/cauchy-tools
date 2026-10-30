#pragma once
#include <map>
#include <string>

// Per-run parameters, read from the params.dat that polly writes into each
// batch run directory. One "key value" pair per line.
//
// Only ever used in batch mode, which main selects from the command line.
// A serial run never calls load(), so every get() hands back its fallback and
// the hard coded Params:: values stand.
class BatchParamLoader {
public:
    // read <dir>/params.dat, only called in batch mode
    void load(const std::string& dir);

    bool loaded() const { return m_loaded; }

    double get(const std::string& key, double fallback) const;

    // moan if the run was made on a different grid to the one compiled in,
    // which would otherwise mis-map every coordinate without complaint
    void check_grid() const;

    void hello() const;

private:
    std::map<std::string, double> m_vals;
    bool m_loaded = false;
    bool m_tried  = false;
    std::string m_path;
};
