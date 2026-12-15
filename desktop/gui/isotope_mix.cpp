#include <QtCore>
#include <cmath>
#include <cstdio>
#include <clocale>
#include "input_widgets.h"

extern "C" {
#include "../set_reader.h"
}

// A single isotope-variable site, with a spin-zero complement.
// Relative strengths in SSP are Hilbert-space traces. The final CSV uses
// the full model's dimension as a common reference, preserving the old
// GUI scale in the fully enriched limit.

// A cancellation marker belongs to the helper's working directory,
// not the input SSP directory. The GUI waits for this helper to reap
// its active child rather than killing the wrapper and orphaning it.
static QString cancellationMarker;

static bool cancelled()
{
    return !cancellationMarker.isEmpty() && QFileInfo::exists(cancellationMarker);
}

static int fail(const QString &message)
{
    const QByteArray msg = (cancelled() ? QString("Cancelled.") : message).toUtf8();
    std::fprintf(stderr, "Isotope mixture: %s\n", msg.constData());
    return 1;
}

static void logLine(const QString &message)
{
    const QByteArray msg = message.toUtf8();
    std::printf("%s\n", msg.constData());
    std::fflush(stdout);
}

static QString num(double value)
{
    return QString::number(value, 'g', 17);
}

static bool writeNew(const QString &path, const QByteArray &data)
{
    if (cancelled() || QFileInfo::exists(path))
        return false;
    QSaveFile file(path);
    return file.open(QIODevice::WriteOnly) &&
        file.write(data) == data.size() && file.commit();
}

static bool run(const QString &program, const QStringList &args,
                const QString &cwd)
{
    if (cancelled())
        return false;
    QProcess child;
    child.setWorkingDirectory(cwd);
    child.setProcessChannelMode(QProcess::ForwardedChannels);
    child.start(program, args);
    if (!child.waitForStarted())
    {
        fail(child.errorString());
        return false;
    }
    while (child.state() != QProcess::NotRunning) {
        if (cancelled()) {
            child.kill();
            // Do not return until the actual worker has stopped.
            if (child.state() != QProcess::NotRunning)
                child.waitForFinished(-1);
            logLine("Cancellation acknowledged; child stopped.");
            return false;
        }
        // A timeout is expected during long calculations.
        child.waitForFinished(100);
    }
    return !cancelled() && child.exitStatus() == QProcess::NormalExit &&
           child.exitCode() == 0;
}

static bool validSsp(const QString &path, unsigned nspins)
{
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly))
        return false;
    QByteArray h = f.read(64);
    if (h.size() != 64 || h.left(8) != QByteArray("SSSPBIN\0", 8))
        return false;
    auto u32 = [&](int offset) {
        quint32 v = 0;
        for (int i = 0; i < 4; ++i)
            v |= quint32(static_cast<unsigned char>(h.at(offset+i))) << (8*i);
        return v;
    };
    return u32(8) == 1 && u32(12) == 64 && u32(16) == nspins;
}

static QByteArray reducedModel(const SSSet &s, int site)
{
    QString body;
    QTextStream out(&body);
    out.setLocale(QLocale::c());
    QVector<int> keep;
    QStringList gammas, shifts;
    for (unsigned i = 0; i < s.model.nspins; ++i)
    {
        if (int(i) == site)
            continue;
        keep.append(int(i));
        gammas.append(num(s.model.gamma_mhz_t[i]));
        shifts.append(num(s.model.shift_ppm[i]));
    }
    out << "# Spin-zero isotope component\n";
    out << gammas.join(' ') << '\n' << shifts.join(' ') << '\n';
    out << num(s.model.field_mt) << '\n';
    for (int i = 0; i < keep.size(); ++i)
        for (int j = i+1; j < keep.size(); ++j)
        {
            double J = s.model.J_hz[keep[i]][keep[j]];
            if (J != 0.0)
                out << i << ' ' << j << ' ' << num(J) << '\n';
        }
    out << "\nGraph 0\n0\n" << num(s.fwhm_hz) << " 0\n";
    out.flush();
    return body.toUtf8();
}

static int calculate(const QString &engine)
{
    const QDir root(QDir::currentPath());
    SSSet s{};
    char error[2048] = {};
    if (ss_set_read("model.set", &s, error, sizeof(error)) != 0)
        return fail(QString::fromLocal8Bit(error));
    if (s.field_sweep || s.model.nspins < 1 || s.model.nspins > SS_MAX_SPINS)
        return fail("This helper supports single fields and 1-16 spin-1/2 nuclei.");

    int site = -1;
    double p = 0.0;
    QString isotope;
    for (unsigned i = 0; i < s.model.nspins; ++i)
    {
        const int id = ssIsotopeIndex(s.model.gamma_mhz_t[i]);
        if (id == SS_N15)
            logLine("15N kept fully enriched (100%).");
        if (id < 0)
            return fail("Unknown isotope at spin " + QString::number(i) +
                        ". Use fully enriched mode for custom gamma.");
        if (id == SS_C13 || id == SS_SI29)
        {
            if (site >= 0)
                return fail("Natural abundance currently supports exactly one 13C or 29Si site. Multiple sites require all isotopologues.");
            site = int(i);
            p = id == SS_C13 ? 0.0107 : 0.04685;
            isotope = QString::fromLatin1(ssIsotopePresets[id].name);
        }
    }
    const unsigned n = s.model.nspins;
    const QString present = root.filePath("spectrum.ssp");
    const QString absent = root.filePath("absent.ssp");
    const QString manifest = root.filePath("isotope-mixture.json");
    if (QFileInfo::exists(present) || QFileInfo::exists(absent) ||
        QFileInfo::exists(manifest))
        return fail("Output already exists; use a new calculation directory.");

    if (site < 0)
    {
        logLine("No variable C/Si site: using all nuclei as specified.");
        if (!run(engine,
                {"model.set", "spectrum.ssp", "--binary"},
                root.path()) ||
            !validSsp(present, n))
            return fail("Calculation failed.");

        return 0;
    }

    if (n > 1 && !writeNew(root.filePath("absent.set"), reducedModel(s, site)))
        return fail("Cannot create absent.set.");

    logLine(QString("Natural abundance: spin %1 (%2), p = %3 %")
        .arg(site).arg(isotope).arg(num(100*p)));
    logLine("Other listed spin-1/2 nuclei fixed; deuterium neglected.");
    logLine("Component 1: magnetic isotope present");
    if (!run(engine, {"model.set", "spectrum.ssp", "--binary"}, root.path()) ||
        !validSsp(present, n))
        return fail("Present-isotope calculation failed.");

    logLine("Component 2: spin-zero isotope present");
    if (n > 1)
    {
        if (!run(engine, {"absent.set", "absent.ssp", "--binary"}, root.path()) ||
            !validSsp(absent, n-1))
            return fail("Spin-zero-isotope calculation failed.");
    }
    else
        logLine("No remaining spins: zero spectrum, no diagonalization needed.");

    QJsonObject metadata;
    metadata["version"] = 1;
    metadata["site"] = site;
    metadata["isotope"] = isotope;
    metadata["probability_present"] = p;
    metadata["probability_absent"] = 1-p;
    metadata["nspins_present"] = int(n);
    metadata["nspins_absent"] = int(n)-1;
    metadata["dimension_present"] = int(1u << n);
    metadata["dimension_absent"] = int(1u << (n-1));
    metadata["present_coefficient"] = p;
    metadata["absent_coefficient"] = 2*(1-p);
    metadata["present_file"] = "spectrum.ssp";
    metadata["absent_file"] = n > 1 ? "absent.ssp" : "";
    metadata["normalization"] = "D_present times population-weighted per-state strengths";
    metadata["assumptions"] = "One variable site; spin-zero complement; no isotope shifts of remaining nuclei; deuterium neglected";
    if (!writeNew(manifest, QJsonDocument(metadata).toJson(QJsonDocument::Indented)))
        return fail("Cannot save isotope-mixture.json.");
    if (cancelled())
        return fail("Cancelled.");
    logLine("ISOTOPE MIXTURE CALCULATION COMPLETED");
    return 0;
}

static bool parsePoint(const QByteArray &row, double &x, double &y)
{
    const QList<QByteArray> parts = row.trimmed().split(',');
    if (parts.size() != 2)
        return false;
    bool okX, okY;
    x = parts[0].toDouble(&okX);
    y = parts[1].toDouble(&okY);
    return okX && okY && std::isfinite(x) && std::isfinite(y) && x >= 0 && y >= 0;
}

// Both renderers get exactly the same local grid specification. Refuse
// mismatched grids instead of implicitly interpolating or scaling peaks.
static bool combine(const QString &presentPath, const QString &absentPath,
                    const QString &outPath, double p)
{
    if (cancelled() || QFileInfo::exists(outPath))
        return false;
    QFile a(presentPath), b(absentPath);
    const bool hasB = !absentPath.isEmpty();
    if (!a.open(QIODevice::ReadOnly) ||
        a.readLine().trimmed() != "frequency_hz,intensity")
        return false;
    if (hasB && (!b.open(QIODevice::ReadOnly) ||
        b.readLine().trimmed() != "frequency_hz,intensity"))
        return false;
    QSaveFile out(outPath);
    if (!out.open(QIODevice::WriteOnly))
        return false;
    QTextStream stream(&out);
    stream.setLocale(QLocale::c());
    stream << "frequency_hz,intensity\n";
    double previous = -1;
    qsizetype count = 0;
    while (!a.atEnd())
    {
        if ((count % 4096)==0 && cancelled())
            return false; // QSaveFile discards the uncommitted output.
        double x, y, xb = 0, z = 0;
        if (!parsePoint(a.readLine(), x, y) || x <= previous ||
            (hasB && (b.atEnd() || !parsePoint(b.readLine(), xb, z) || xb != x)))
            return false;
        double value = p*y + 2*(1-p)*z;
        if (!std::isfinite(value))
            return false;
        stream << num(x) << ',' << num(value) << '\n';
        if (stream.status() != QTextStream::Ok)
            return false;
        previous = x;
        ++count;
    }
    if (count < 2 || a.error() != QFileDevice::NoError ||
        (hasB && (!b.atEnd() || b.error() != QFileDevice::NoError)))
        return false;
    stream.flush();
    if (cancelled() || stream.status() != QTextStream::Ok || !out.commit())
        return false;
    logLine(QString("Weighted spectrum: %1 points; identical grids verified").arg(count));
    return true;
}

static int window(const QStringList &args)
{
    // args = executable, window, reader, jobDir, lo, hi, step, fwhm, output [--overview]
    const QString reader = args[2];
    const QDir root(args[3]);
    const QDir preview(QDir::currentPath());
    QFile file(root.filePath("isotope-mixture.json"));
    if (!file.open(QIODevice::ReadOnly))
        return fail("Missing mixture metadata.");
    QJsonParseError err;
    QJsonDocument doc = QJsonDocument::fromJson(file.readAll(), &err);
    if (err.error != QJsonParseError::NoError || !doc.isObject())
        return fail("Invalid mixture metadata.");
    const auto meta = doc.object();
    const int n = meta.value("nspins_present").toInt();
    const double p = meta.value("probability_present").toDouble(-1);
    if (meta.value("version").toInt() != 1 || n < 1 || n > SS_MAX_SPINS ||
        !std::isfinite(p) || p <= 0 || p >= 1 ||
        meta.value("nspins_absent").toInt(-1) != n-1 ||
        !validSsp(root.filePath("spectrum.ssp"), unsigned(n)) ||
        (n > 1 && !validSsp(root.filePath("absent.ssp"), unsigned(n-1))))
        return fail("Invalid mixture components.");

    // Keep per-component spectra next to the combined result, for QA.
    const QString a = preview.filePath("isotope-present.csv");
    const QString b = n > 1 ? preview.filePath("isotope-absent.csv") : QString();
    const QString output = preview.absoluteFilePath(args[8]);
    if (QFileInfo::exists(a) || (!b.isEmpty() && QFileInfo::exists(b)) ||
        QFileInfo::exists(output))
        return fail("Preview output already exists.");
    const QStringList common = {"--window", args[4], args[5], args[6], args[7]};
    auto render = [&](const QString &input, const QString &target) {
        QStringList cmd{input};
        cmd.append(common);
        cmd.append(target);
        if (args.size() == 10)
            cmd.append("--overview");
        return run(reader, cmd, preview.path());
    };
    if (!render(root.filePath("spectrum.ssp"), a) ||
        (n > 1 && !render(root.filePath("absent.ssp"), b)))
        return fail("Component spectrum rendering failed.");
    if (!combine(a, b, output, p))
        return fail("Cannot combine component spectra.");
    logLine(QString("Coefficients on raw SSP spectra: %1 and %2")
            .arg(num(p)).arg(num(2*(1-p))));
    if (cancelled())
        return fail("Cancelled.");
    logLine("ISOTOPE MIXTURE PREVIEW COMPLETED");
    return 0;
}

int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    std::setlocale(LC_NUMERIC, "C");
    const QStringList args = app.arguments();
    if (args.size() == 3 && args[1] == "calculate") {
        cancellationMarker=QDir::current().filePath("calculation-cancelled.txt");
        return cancelled() ? fail("Cancelled.") : calculate(args[2]);
    }
    if (args.size() >= 9 && args[1] == "window" &&
        (args.size() == 9 || (args.size() == 10 && args[9] == "--overview"))) {
        cancellationMarker=QDir::current().filePath("render-cancelled.txt");
        return cancelled() ? fail("Cancelled.") : window(args);
    }
    return fail("Usage: SpinSpecIsotopeMix calculate engine | window reader jobDir lo hi step fwhm output.csv [--overview]");
}
