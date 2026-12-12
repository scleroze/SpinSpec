#include <QTimer>
#include <QtWidgets>
#include <cmath>
#include "spectrum_view.h"
#include <QProcess>
#include <QProcessEnvironment>
#include <QTemporaryDir>
#include <QCloseEvent>
#include <QTextCursor>

class MainWindow : public QMainWindow
{
public:
    QProcess *calculation = nullptr;

protected:
    void closeEvent(QCloseEvent *event) override
    {
        if (calculation &&
            calculation->state() != QProcess::NotRunning)
        {
            QMessageBox::information(
                this, "Calculation running",
                "Please finish the calculation first.");
            event->ignore();
            return;
        }

        QMainWindow::closeEvent(event);
    }
};
#include <QSaveFile>
#include <QTextStream>
#include <clocale>

extern "C" {
#include "../set_reader.h"
}
#include "spin_groups.h"
#include "input_widgets.h"

int main(int argc, char *argv[])
{
    QApplication app(argc, argv);
    std::setlocale(LC_NUMERIC, "C");

    MainWindow window;
    window.setWindowTitle("SpinSpec Desktop");
    window.resize(1280, 800);

    auto *splitter = new QSplitter(Qt::Horizontal);
    window.setCentralWidget(splitter);

    auto *left = new QWidget;
    auto *layout = new QVBoxLayout(left);
    auto *form = new QFormLayout;

    auto *n = new QSpinBox;
    n->setRange(1, 16);
    n->setValue(2);

    auto *field = new CompactDoubleSpinBox;
    field->setLocale(QLocale::c());
    field->setDecimals(9);
    field->setRange(0, 100000);
    field->setValue(0.05);
    field->setSuffix(" mT");

    auto *width = new CompactDoubleSpinBox;
    width->setLocale(QLocale::c());
    width->setDecimals(6);
    width->setRange(0.000001, 1000);
    width->setValue(0.5);
    width->setSuffix(" Hz");

    form->addRow("Number of spins:", n);
    form->addRow("Magnetic field:", field);
    form->addRow("FWHM:", width);

    auto *composition = new QComboBox;
    composition->addItem("Fully enriched (100%)");
    composition->addItem("Natural abundance (C/Si)");
    composition->setToolTip(
        "Natural mode: one 13C or 29Si site, other nuclei fixed. "
        "Deuterium is neglected. Natural nitrogen is not supported. "
        "Changing mode requires a new calculation.");
    form->addRow("Isotope composition:", composition);
    layout->addLayout(form);

    auto *spins = new QTableWidget;
    spins->setColumnCount(4);
    spins->setHorizontalHeaderLabels(
        {"Gamma / 2pi (MHz/T)", "Shift (ppm)", "Group", "Isotope"});
    spins->horizontalHeader()->setSectionResizeMode(
        QHeaderView::Stretch);

    spins->horizontalHeader()->setSectionResizeMode(
        2, QHeaderView::ResizeToContents);
    spins->horizontalHeaderItem(2)->setToolTip(
        "Automatic groups from gamma, shift and J profiles. "
        "Not a proof of magnetic equivalence.");

    // Move only the visual column; existing logical indices are preserved.
    auto *spinHeader = spins->horizontalHeader();
    spinHeader->setSectionResizeMode(3, QHeaderView::Fixed);
    spins->setColumnWidth(3, 94);
    spinHeader->moveSection(spinHeader->visualIndex(3), 0);
    spins->horizontalHeaderItem(3)->setToolTip(
        "Spin-1/2 isotope presets; gamma remains editable.");

    auto *matrix = new QTableWidget;
    matrix->horizontalHeader()->setDefaultSectionSize(80);

    auto *tabs = new QTabWidget;
    tabs->addTab(spins, "Nuclear parameters");
    tabs->addTab(matrix, "J-coupling matrix (Hz)");
    layout->addWidget(tabs);

    auto resizeModel = [=](int count)
    {
        QSignalBlocker blocker(matrix);
        QSignalBlocker spinBlocker(spins);

        spins->setRowCount(count);
        matrix->setRowCount(count);
        matrix->setColumnCount(count);

        QStringList labels;

        for (int i = 0; i < count; ++i)
        {
            labels << QString::number(i);

            if (!spins->item(i, 0))
                spins->setItem(i, 0, new QTableWidgetItem(
                    i == 1 ? "17.24" : "42.57747892"));

            if (!spins->item(i, 1))
                spins->setItem(i, 1,
                    new QTableWidgetItem("0"));

            for (int j = 0; j < count; ++j)
            {
                if (!matrix->item(i, j))
                {
                    QString value = "0";

                    if ((i == 0 && j == 1) ||
                        (i == 1 && j == 0))
                        value = "11";

                    if (i == j)
                        value = "-";

                    auto *item = new QTableWidgetItem(value);

                    if (i >= j)
                        item->setFlags(
                            item->flags() & ~Qt::ItemIsEditable);

                    matrix->setItem(i, j, item);
                }
            }
        }

        spins->setVerticalHeaderLabels(labels);
        matrix->setHorizontalHeaderLabels(labels);
        matrix->setVerticalHeaderLabels(labels);
    };

    QObject::connect(
        n, &QSpinBox::valueChanged, &window, resizeModel);

    QObject::connect(
        matrix, &QTableWidget::cellChanged, &window,
        [=](int i, int j)
        {
            if (i >= j)
                return;

            QSignalBlocker blocker(matrix);

            auto *upper = matrix->item(i, j);
            auto *lower = matrix->item(j, i);

            bool ok = false;
            QString text = upper->text();
            text.replace(',', '.');
            double value = text.toDouble(&ok);

            if (!ok || !std::isfinite(value))
            {
                upper->setText(lower->text());
                return;
            }

            text = QString::number(value, 'g', QLocale::FloatingPointShortest);
            upper->setText(text);
            lower->setText(text);
        });

    resizeModel(n->value());

    auto refreshGroups = [=]()
    {
        QSignalBlocker blocker(spins);
        SSModel model{};
        model.nspins = unsigned(n->value());

        auto readCell = [](QTableWidget *table, int row, int col,
                           double &value)
        {
            auto *item = table->item(row,col);
            if (!item)
                return false;
            QString text = item->text().trimmed();
            text.replace(',', '.');
            bool ok = false;
            value = text.toDouble(&ok);
            return ok && std::isfinite(value);
        };

        int count = int(model.nspins);
        bool valid = true;
        for (int i = 0; i < count; ++i)
        {
            if (!readCell(spins,i,0,model.gamma_mhz_t[i]) ||
                !readCell(spins,i,1,model.shift_ppm[i]))
                valid = false;
            for (int j = i+1; j < count; ++j)
                if (!readCell(matrix,i,j,model.J_hz[i][j]))
                    valid = false;
        }

        auto groups = valid ? ssSuggestGroups(model)
                            : std::vector<int>(count,-1);
        for (int i = 0; i < count; ++i)
        {
            ssRefreshIsotopeCell(spins, i);
            auto *item = spins->item(i,2);
            if (!item)
            {
                item = new QTableWidgetItem;
                item->setFlags(item->flags() & ~Qt::ItemIsEditable);
                item->setTextAlignment(Qt::AlignCenter);
                spins->setItem(i,2,item);
            }
            item->setText(valid ? QString::number(groups[i])
                                : QString("?"));
            QStringList members;
            if (valid)
                for (int j = 0; j < count; ++j)
                    if (groups[j] == groups[i])
                        members << QString::number(j);
            item->setToolTip(valid
                ? QString("Group %1; spins: %2")
                    .arg(groups[i]).arg(members.join(", "))
                : QString("Invalid model parameters"));
        }
    };

    QObject::connect(n, &QSpinBox::valueChanged,
        &window, [=](int) { refreshGroups(); });
    QObject::connect(spins, &QTableWidget::cellChanged,
        &window, [=](int, int col) {
            if (col < 2) refreshGroups();
        });
    QObject::connect(matrix, &QTableWidget::cellChanged,
        &window, [=](int i, int j) {
            if (i < j) refreshGroups();
        });
    refreshGroups();

    auto *calculate = new QPushButton("Calculate spectrum");
    calculate->setEnabled(true);
    layout->addWidget(calculate);

    auto *rebroaden = new QPushButton("Apply linewidth");
    rebroaden->setEnabled(false);
    layout->addWidget(rebroaden);

    QString cachedJob;

    auto *spectrum = new SpectrumView("No spectrum calculated");
    spectrum->setAlignment(Qt::AlignCenter);
    spectrum->setStyleSheet("background: white; color: gray;");

    splitter->addWidget(left);
    auto *right = new QSplitter(Qt::Vertical);

    auto *runLog = new QPlainTextEdit;
    runLog->setReadOnly(true);
    runLog->setFont(QFont("Consolas", 10));
    runLog->setPlaceholderText("Calculation log");

    auto *plotPanel = new QWidget;
    auto *plotLayout = new QVBoxLayout(plotPanel);
    plotLayout->setContentsMargins(0, 0, 0, 0);

    auto *windowControls = new QWidget;
    auto *windowLayout = new QGridLayout(windowControls);
    windowLayout->setContentsMargins(5, 2, 5, 2);

    auto *windowMode = new QComboBox;
    windowMode->addItem("Full spectrum", -1);

    auto *windowCenter = new CompactDoubleSpinBox;
    windowCenter->setLocale(QLocale::c());
    windowCenter->setDecimals(6);
    windowCenter->setRange(0.0, 1e15);
    windowCenter->setSingleStep(10.0);
    windowCenter->setKeyboardTracking(false);

    auto *windowHalf = new CompactDoubleSpinBox;
    windowHalf->setLocale(QLocale::c());
    windowHalf->setDecimals(6);
    windowHalf->setRange(0.000001, 1e9);
    windowHalf->setValue(20.0);
    windowHalf->setSingleStep(5.0);
    windowHalf->setKeyboardTracking(false);

    windowLayout->addWidget(new QLabel("Frequency window:"), 0, 0);
    windowLayout->addWidget(windowMode, 0, 1, 1, 3);
    windowLayout->addWidget(new QLabel("Center (Hz):"), 1, 0);
    windowLayout->addWidget(windowCenter, 1, 1);
    windowLayout->addWidget(new QLabel("Half-width (Hz):"), 1, 2);
    windowLayout->addWidget(windowHalf, 1, 3);
    windowLayout->setColumnStretch(1, 1);
    windowLayout->setColumnStretch(3, 1);

    auto refreshWindowControls = [=]()
    {
        int mode = windowMode->currentData().toInt();
        windowCenter->setEnabled(mode != -1);
        windowCenter->setReadOnly(mode != -2);
        windowHalf->setEnabled(mode != -1);

        if (mode >= 0)
            windowCenter->setValue(
                windowMode->currentData(Qt::UserRole+1).toDouble());
    };

    QObject::connect(windowMode, &QComboBox::currentIndexChanged,
        &window, [=](int) { refreshWindowControls(); });
    refreshWindowControls();
    windowControls->setEnabled(false);

    plotLayout->addWidget(windowControls);
    plotLayout->addWidget(spectrum, 1);
    right->addWidget(plotPanel);
    right->addWidget(runLog);
    right->setSizes({560, 200});
    right->setStretchFactor(0, 1);

    splitter->addWidget(right);
    splitter->setSizes({460, 820});
    splitter->setStretchFactor(1, 1);



    auto invalidateSpectrum = [=, &cachedJob, &window]()
    {
        if (cachedJob.isEmpty())
            return;

        cachedJob.clear();
        rebroaden->setEnabled(false);
        windowControls->setEnabled(false);

        spectrum->setText(
            "Spin system changed.\nCalculate spectrum again.");

        window.statusBar()->showMessage(
            "New calculation required");
    };

    QObject::connect(
        n, &QSpinBox::valueChanged,
        &window, invalidateSpectrum);

    QObject::connect(
        composition, &QComboBox::currentIndexChanged,
        &window, invalidateSpectrum);

    QObject::connect(
        field, &QDoubleSpinBox::valueChanged,
        &window, invalidateSpectrum);

    QObject::connect(
        spins, &QTableWidget::cellChanged,
        &window, invalidateSpectrum);

    QObject::connect(
        matrix, &QTableWidget::cellChanged,
        &window, invalidateSpectrum);

    QObject::connect(
        width, &QDoubleSpinBox::valueChanged, &window,
        [=, &cachedJob, &window](double)
        {
            if (!cachedJob.isEmpty())
                window.statusBar()->showMessage(
                    "Linewidth changed. Click Apply linewidth.");
        });

    SSSet loadedSet{};
    QString loadedPath;

    auto *fileMenu = window.menuBar()->addMenu("&File");

    auto *openAction = fileMenu->addAction("&Open...");
    openAction->setShortcut(QKeySequence::Open);

    QObject::connect(
        openAction, &QAction::triggered, &window,
        [=, &window, &loadedSet, &loadedPath]()
        {
            QString path = QFileDialog::getOpenFileName(
                &window,
                "Open spin system",
                loadedPath.isEmpty()
                    ? QDir::currentPath()
                    : QFileInfo(loadedPath).absolutePath(),
                "SpinSpec models (*.set);;All files (*)"
            );

            if (path.isEmpty())
                return;

            SSSet s{};
            char error[2048] = {};

            QByteArray nativePath = QFile::encodeName(path);

            if (ss_set_read(nativePath.constData(),
                            &s, error, sizeof(error)) != 0)
            {
                QMessageBox::critical(
                    &window, "Cannot open model",
                    QString::fromLocal8Bit(error));
                return;
            }

            if (s.field_sweep)
            {
                QMessageBox::warning(
                    &window, "Field sweep",
                    "Field sweeps are not supported "
                    "by this GUI yet.");
                return;
            }

            auto fits = [](QDoubleSpinBox *box, double v)
            {
                return v >= box->minimum()
                    && v <= box->maximum()
                    && QString::number(
                        v, 'f', box->decimals()
                    ).toDouble() == v;
            };

            if (!fits(field, s.model.field_mt) ||
                !fits(width, s.fwhm_hz))
            {
                QMessageBox::warning(
                    &window, "Unsupported parameters",
                    "Field or linewidth exceeds the "
                    "editor range or precision.");
                return;
            }

            QSignalBlocker bn(n);
            QSignalBlocker bs(spins);
            QSignalBlocker bm(matrix);

            int count = int(s.model.nspins);

            n->setValue(count);
            resizeModel(count);

            field->setValue(s.model.field_mt);
            width->setValue(s.fwhm_hz);

            for (int i = 0; i < count; ++i)
            {
                spins->item(i, 0)->setText(
                    QString::number(
                        s.model.gamma_mhz_t[i], 'g', QLocale::FloatingPointShortest));

                spins->item(i, 1)->setText(
                    QString::number(
                        s.model.shift_ppm[i], 'g', QLocale::FloatingPointShortest));

                for (int j = i + 1; j < count; ++j)
                {
                    QString value = QString::number(
                        s.model.J_hz[i][j], 'g', QLocale::FloatingPointShortest);

                    matrix->item(i, j)->setText(value);
                    matrix->item(j, i)->setText(value);
                }
            }

            refreshGroups();
            invalidateSpectrum();
            loadedSet = s;
            loadedPath = path;

            window.setWindowTitle(
                "SpinSpec Desktop - " +
                QFileInfo(path).fileName());

            window.statusBar()->showMessage(
                QString("Loaded %1 spins: %2")
                    .arg(count)
                    .arg(QFileInfo(path).fileName()));
        });


    auto saveModel = [=, &window, &loadedSet, &loadedPath]
                     (bool saveAs,
                      const QString &snapshotPath = QString()) -> bool
    {
        SSSet s = loadedSet;

        if (loadedPath.isEmpty())
        {
            s = SSSet{};
            s.x_left = s.x_right = NAN;

            for (unsigned i = 0; i < SS_MAX_SPINS; ++i)
                s.y_min[i] = s.y_max[i] = NAN;
        }

        s.model = SSModel{};
        s.model.nspins = n->value();
        s.model.field_mt = field->value();

        s.field_sweep = 0;
        s.field_stop_mt = s.model.field_mt;
        s.field_step_mt = 0;

        s.fwhm_hz = width->value();

        auto readCell = [](QTableWidget *table,
                           int row, int col, double &value)
        {
            auto *item = table->item(row, col);

            if (!item)
                return false;

            QString text = item->text().trimmed();
            text.replace(',', '.');

            bool ok = false;
            value = text.toDouble(&ok);

            return ok && std::isfinite(value);
        };

        unsigned count = s.model.nspins;

        for (unsigned i = 0; i < count; ++i)
        {
            if (!readCell(spins, i, 0,
                          s.model.gamma_mhz_t[i]) ||
                !readCell(spins, i, 1,
                          s.model.shift_ppm[i]))
            {
                QMessageBox::warning(
                    &window, "Invalid input",
                    QString("Invalid nuclear parameters at spin %1")
                        .arg(i));
                return false;
            }

            for (unsigned j = i + 1; j < count; ++j)
            {
                if (!readCell(matrix, i, j,
                              s.model.J_hz[i][j]))
                {
                    QMessageBox::warning(
                        &window, "Invalid input",
                        QString("Invalid coupling J(%1,%2)")
                            .arg(i).arg(j));
                    return false;
                }
            }
        }

        // Preserve valid graph references.
        unsigned kept = 0;

        for (unsigned i = 0; i < s.graph_count; ++i)
        {
            if (s.graph[i] >= count)
                continue;

            s.graph[kept] = s.graph[i];
            s.graph_height[kept] = s.graph_height[i];
            s.y_min[kept] = s.y_min[i];
            s.y_max[kept] = s.y_max[i];

            ++kept;
        }

        s.graph_count = kept;

        if (s.graph_count == 0)
        {
            s.graph_count = 1;
            s.graph[0] = 0;
            s.graph_height[0] = 0;
            s.y_min[0] = s.y_max[0] = NAN;
        }

        QString path = snapshotPath.isEmpty()
            ? loadedPath : snapshotPath;

        if (snapshotPath.isEmpty() && (saveAs || path.isEmpty()))
        {
            QFileDialog dialog(
                &window,
                "Save spin system",
                path.isEmpty() ? "model.set" : path,
                "SpinSpec models (*.set)");

            dialog.setAcceptMode(QFileDialog::AcceptSave);
            dialog.setDefaultSuffix("set");

            if (dialog.exec() != QDialog::Accepted)
                return false;

            path = dialog.selectedFiles().first();
        }

        auto num = [](double v)
        {
            return QString::number(
                v, 'g', QLocale::FloatingPointShortest);
        };

        auto bound = [=](double v)
        {
            return std::isnan(v) ? QString("auto") : num(v);
        };

        QString body;
        QTextStream out(&body);
        out.setLocale(QLocale::c());

        QStringList values;

        for (unsigned i = 0; i < count; ++i)
            values << num(s.model.gamma_mhz_t[i]);

        out << values.join(' ') << '\n';
        values.clear();

        for (unsigned i = 0; i < count; ++i)
            values << num(s.model.shift_ppm[i]);

        out << values.join(' ') << '\n';

        out << num(s.model.field_mt) << '\n';

        for (unsigned i = 0; i < count; ++i)
            for (unsigned j = i + 1; j < count; ++j)
                if (s.model.J_hz[i][j] != 0)
                    out << i << ' ' << j << ' '
                        << num(s.model.J_hz[i][j]) << '\n';

        out << "\nGraph";

        for (unsigned i = 0; i < s.graph_count; ++i)
            out << ' ' << s.graph[i];

        out << '\n';
        values.clear();

        for (unsigned i = 0; i < s.graph_count; ++i)
            values << num(s.graph_height[i]);

        out << values.join(' ') << '\n';

        out << num(s.fwhm_hz) << ' '
            << num(s.half_width_hz) << '\n';

        out << "XRange "
            << bound(s.x_left) << ' '
            << bound(s.x_right) << '\n';

        QStringList ymin, ymaxList;

        for (unsigned i = 0; i < s.graph_count; ++i)
        {
            ymin << bound(s.y_min[i]);
            ymaxList << bound(s.y_max[i]);
        }

        out << "YRange "
            << ymin.join(',') << ' '
            << ymaxList.join(',') << '\n';

        out.flush();

        QByteArray data = "# ";
        data += (s.title[0] ? s.title : "SpinSpec model");
        data += '\n';
        data += body.toUtf8();

        QSaveFile file(path);

        if (!file.open(QIODevice::WriteOnly) ||
            file.write(data) != data.size() ||
            !file.commit())
        {
            QMessageBox::critical(
                &window, "Cannot save model",
                file.errorString());
            return false;
        }

        if (!snapshotPath.isEmpty())
            return true;

        loadedSet = s;
        loadedPath = path;

        window.setWindowTitle(
            "SpinSpec Desktop - " +
            QFileInfo(path).fileName());

        window.statusBar()->showMessage(
            "Saved: " + path);
        return true;
    };

    auto *saveAction = fileMenu->addAction("&Save");
    saveAction->setShortcut(QKeySequence::Save);

    QObject::connect(
        saveAction, &QAction::triggered, &window,
        [saveModel]() { saveModel(false); });

    auto *saveAsAction = fileMenu->addAction("Save &As...");
    saveAsAction->setShortcut(QKeySequence::SaveAs);

    QObject::connect(
        saveAsAction, &QAction::triggered, &window,
        [saveModel]() { saveModel(true); });

    fileMenu->addSeparator();

    auto *exitAction = fileMenu->addAction("E&xit");

    QObject::connect(
        exitAction, &QAction::triggered,
        &window, &QWidget::close);


    auto *process = new QProcess(&window);
    window.calculation = process;

    process->setProcessChannelMode(QProcess::MergedChannels);

    auto appendOutput = [=]()
    {
        runLog->moveCursor(QTextCursor::End);
        runLog->insertPlainText(
            QString::fromLocal8Bit(
                process->readAllStandardOutput()));
        runLog->ensureCursorVisible();
    };

    QObject::connect(
        process, &QProcess::readyReadStandardOutput,
        &window, appendOutput);

    auto restoreUi = [=, &cachedJob]()
    {
        left->setEnabled(true);
        fileMenu->setEnabled(true);
        rebroaden->setEnabled(!cachedJob.isEmpty());
        windowControls->setEnabled(!cachedJob.isEmpty());
    };


    auto *render = new QProcess(&window);
    render->setProcessChannelMode(QProcess::MergedChannels);

    auto renderLog = [=]()
    {
        runLog->moveCursor(QTextCursor::End);
        runLog->insertPlainText(
            QString::fromLocal8Bit(render->readAllStandardOutput()));
        runLog->ensureCursorVisible();
    };

    auto finishPreview = [=, &window](const QString &message, bool ok)
    {
        restoreUi();
        window.calculation = process;

        if (!ok &&
            render->property("retainSpectrum").toBool() &&
            spectrum->hasSpectrum())
        {
            window.statusBar()->showMessage(
                message + " (previous spectrum retained)");
            return;
        }

        if (!ok)
            spectrum->setText(
                "Calculation completed\n\nPreview unavailable:\n" + message);

        window.statusBar()->showMessage(message);
    };

    QObject::connect(
        render, &QProcess::readyReadStandardOutput,
        &window, renderLog);

    QObject::connect(
        render, &QProcess::finished, &window,
        [=](int code, QProcess::ExitStatus status)
        {
            renderLog();

            if (code != 0 || status != QProcess::NormalExit)
            {
                finishPreview("Spectrum processing failed", false);
                return;
            }

            if (render->property("stage").toInt() == 0)
            {
                render->setProperty("stage", 1);

                QString tool = QDir(
                    QCoreApplication::applicationDirPath())
                    .absoluteFilePath("../grid_broaden.exe");

                render->start(tool, {
                    "grid.csv",
                    render->property("fwhm").toString(),
                    "spectrum.csv"
                });

                return;
            }

            QString path = QDir(render->workingDirectory())
                .filePath("spectrum.csv");

            double fwhm =
                render->property("fwhm").toDouble();

            double scale =
                std::acos(-1.0) * fwhm / 2.0;

            bool ok = spectrum->loadCsv(
                path,
                render->property("keepZoom").toBool(),
                scale);

            if (ok)
                runLog->appendPlainText(
                    "Display normalization: constant peak height");

            if (ok)
            {
                spectrum->setPresentation(
                    QColor(render->property(
                        "requestCurveColor").toString()),
                    render->property(
                        "requestCurveLabel").toString());

                render->setProperty("displayedWindowKey",
                    render->property("requestWindowKey"));
            }

            finishPreview(
                ok ? "Spectrum displayed"
                   : "Cannot read spectrum.csv", ok);
        });

    QObject::connect(
        render, &QProcess::errorOccurred, &window,
        [=](QProcess::ProcessError error)
        {
            if (error == QProcess::FailedToStart)
                finishPreview(render->errorString(), false);
        });

    auto startPreview = [=, &window](
        const QString &jobDir, double requestedFwhm)
    {
        bool initial = requestedFwhm <= 0;
        bool retain = !initial && spectrum->hasSpectrum();
        render->setProperty("retainSpectrum", retain);
        render->setProperty("keepZoom", false);

        SSSet s{};
        char error[2048] = {};
        QByteArray input = QFile::encodeName(
            QDir(jobDir).filePath("model.set"));

        if (ss_set_read(input.constData(), &s,
                        error, sizeof(error)) != 0)
        {
            finishPreview(QString::fromLocal8Bit(error), false);
            return;
        }

        double fwhm = initial ? s.fwhm_hz : requestedFwhm;
        double step = std::min(0.01, fwhm/10.0);
        double span = 0;
        QVector<double> refs;

        for (unsigned i = 0; i < s.model.nspins; ++i)
        {
            double ref = std::abs(s.model.field_mt * 1000.0 *
                s.model.gamma_mhz_t[i] *
                (1.0 - s.model.shift_ppm[i]*1e-6));

            if (!std::isfinite(ref))
            {
                finishPreview("Invalid reference frequency", false);
                return;
            }

            refs.append(ref);
            span += ref;
            for (unsigned j = i+1; j < s.model.nspins; ++j)
                span += std::abs(s.model.J_hz[i][j]);
        }

        bool mixed = QFileInfo::exists(
            QDir(jobDir).filePath("isotope-mixture.json"));
        bool fullFits = std::isfinite(span) &&
                        step > 0 && span/step <= 1999990;
        // A mixture requires an identical absolute grid for both models.
        // For Full spectrum use the common Hamiltonian span bound, with
        // the same guard and size limit as the local reader.
        double fullHi = std::max(step, span+step);
        if (mixed && fullFits)
        {
            double intervals = std::ceil(fullHi/step);
            double actualStep = fullHi/intervals;
            double nodes = intervals + 2*std::ceil(100.0/actualStep) + 3;
            fullFits = std::isfinite(nodes) && nodes <= 1999980;
        }

        if (initial)
        {
            QSignalBlocker blocker(windowMode);
            windowMode->clear();
            windowMode->addItem("Full spectrum", -1);

            auto groups = ssSuggestGroups(s.model);

            for (unsigned i = 0; i < s.model.nspins; ++i)
            {
                // One reference per group, using its first member.
                // These are windows of the total spectrum, not group spectra.
                int group = groups[i];
                if (std::find(groups.begin(), groups.begin()+i, group)
                    != groups.begin()+i)
                    continue;

                QStringList members;
                for (unsigned j = 0; j < s.model.nspins; ++j)
                    if (groups[j] == group)
                        members << QString::number(j);

                double g = s.model.gamma_mhz_t[i];
                double d = s.model.shift_ppm[i];
                int isotopeId = ssIsotopeIndex(g);
                QString isotope = isotopeId >= 0
                    ? QString::fromLatin1(ssIsotopePresets[isotopeId].name)
                    : QString("%1 MHz/T").arg(g,0,'g',7);

                QString label = QString("Group %1 (%2, %3 ppm; %4 %5)")
                    .arg(group).arg(isotope).arg(d,0,'g',8)
                    .arg(int(members.size()))
                    .arg(members.size() == 1 ? "spin" : "spins");
                windowMode->addItem(label,int(i));
                windowMode->setItemData(windowMode->count()-1,
                    refs[int(i)], Qt::UserRole+1);
                windowMode->setItemData(windowMode->count()-1,
                    QString("Spins: %1. Reference spin: %2. Total spectrum.")
                        .arg(members.join(", ")).arg(i), Qt::ToolTipRole);
            }

            windowMode->addItem("Custom range", -2);
            windowMode->setCurrentIndex(fullFits ? 0 : 1);
            refreshWindowControls();

            if (!fullFits)
                runLog->appendPlainText(
                    "Full grid too large; using first spin reference.");
        }

        int mode = windowMode->currentData().toInt();
        bool local = mode != -1;
        double lo = 0, hi = 0;
        QString windowKey = "full";
        auto num = [](double value)
        { return QString::number(value, 'g', 17); };

        if (!local && !fullFits)
        {
            finishPreview(
                "Full grid too large. Select a spin or custom window.", false);
            return;
        }

        if (local)
        {
            if (mode < -2 || mode >= refs.size())
            {
                finishPreview("Invalid window selection", false);
                return;
            }
            double center = mode == -2 ? windowCenter->value() : refs[mode];
            double half = windowHalf->value();
            lo = std::max(0.0, center-half);
            hi = center+half;
            const double guard = 100.0;
            double intervals = std::ceil((hi-lo)/step);
            double actualStep = (hi-lo)/intervals;
            double nodes = intervals + 2*std::ceil(guard/actualStep) + 3;

            if (!std::isfinite(nodes) || !std::isfinite(hi) ||
                intervals < 1 || actualStep <= 0 ||
                lo+actualStep == lo || hi-actualStep == hi ||
                nodes > 2000000)
            {
                finishPreview(
                    "Local grid too large or step below frequency precision. "
                    "Reduce half-width or increase FWHM.", false);
                return;
            }
            windowKey = "local:" + num(lo) + ":" + num(hi);
        }

        QColor color(35,35,35);

        if (mode == -2)
            color = QColor(130,50,170);

        if (mode >= 0)
        {
            double g = s.model.gamma_mhz_t[mode];

            int isotopeId = ssIsotopeIndex(g);
            if (isotopeId == SS_H1)
                color = QColor(30,90,190);
            else if (isotopeId == SS_P31)
                color = QColor(200,35,35);
            else
                color = QColor(20,130,65);
        }

        render->setProperty("requestCurveColor", color.name());
        render->setProperty("requestCurveLabel",
            windowMode->currentText() +
                (mixed ? QString(" | Natural abundance") : QString()));

        render->setProperty("requestWindowKey", windowKey);
        render->setProperty("keepZoom", retain &&
            render->property("displayedWindowKey").toString() == windowKey);

        QDir bin(QCoreApplication::applicationDirPath());
        QString reader = bin.absoluteFilePath("../ssp_read.exe");
        QString broadener = bin.absoluteFilePath("../grid_broaden.exe");
        QString localReader = bin.absoluteFilePath("../ssp_read_window.exe");

        QString mixer = bin.absoluteFilePath("SpinSpecIsotopeMix.exe");
        if (((local || mixed) && !QFileInfo(localReader).isFile()) ||
            (mixed && !QFileInfo(mixer).isFile()) ||
            (!local && !mixed && (!QFileInfo(reader).isFile() ||
                        !QFileInfo(broadener).isFile())))
        {
            finishPreview("Spectrum processing tools not found", false);
            return;
        }

        QString previewDir = jobDir;
        QString oldGrid = QDir(jobDir).filePath("grid.csv");
        double oldStep = std::min(0.01, s.fwhm_hz/10);
        bool reuseGrid = !local && !initial &&
                         QFileInfo(oldGrid).isFile() && oldStep <= step;

        if (!initial)
        {
            QTemporaryDir preview(QDir(jobDir).filePath("preview-XXXXXX"));
            if (!preview.isValid())
            {
                finishPreview(preview.errorString(), false);
                return;
            }
            previewDir = preview.path();
            preview.setAutoRemove(false);
            runLog->appendPlainText("\nUpdating spectrum; no diagonalization required");
        }

        left->setEnabled(false);
        fileMenu->setEnabled(false);
        windowControls->setEnabled(false);
        if (!retain)
            spectrum->setText("Preparing spectrum...");
        window.statusBar()->showMessage("Preparing spectrum...");
        window.calculation = render;

        render->setWorkingDirectory(previewDir);
        render->setProperty("stage", (local || mixed) ? 2 : (reuseGrid ? 1 : 0));
        render->setProperty("fwhm", num(fwhm));

        if (mixed)
        {
            if (!local)
            {
                lo = 0.0;
                hi = fullHi;
            }
            runLog->appendPlainText(
                "Natural abundance: rendering both cached components");
            render->start(mixer, {
                "window", localReader, jobDir,
                num(lo), num(hi), num(step), num(fwhm), "spectrum.csv"
            });
        }
        else if (local)
        {
            runLog->appendPlainText(QString("Local window: %1 .. %2 Hz")
                                    .arg(num(lo)).arg(num(hi)));
            render->start(localReader, {
                QDir(jobDir).filePath("spectrum.ssp"),
                "--window", num(lo), num(hi), num(step), num(fwhm),
                "spectrum.csv"
            });
        }
        else if (reuseGrid)
        {
            runLog->appendPlainText("Reusing existing frequency grid");
            render->start(broadener, {oldGrid, num(fwhm), "spectrum.csv"});
        }
        else
        {
            render->start(reader, {
                QDir(jobDir).filePath("spectrum.ssp"),
                "--grid", num(step), "grid.csv"
            });
        }
    };

    QObject::connect(
        process, &QProcess::finished, &window,
        [=, &window, &cachedJob](
            int code, QProcess::ExitStatus status)
        {
            appendOutput();

            QString path = QDir(process->workingDirectory())
                .filePath("spectrum.ssp");

            QFile result(path);

            bool valid = result.open(QIODevice::ReadOnly)
                && result.read(8) == QByteArray("SSSPBIN\0", 8);

            if (status == QProcess::NormalExit &&
                code == 0 && valid)
            {
                cachedJob = process->workingDirectory();
                startPreview(cachedJob, 0);
            }
            else
            {
                restoreUi();
                spectrum->setText("Calculation failed");
                window.statusBar()->showMessage(
                    "Calculation failed. See log.");
            }
        });

    QObject::connect(
        process, &QProcess::errorOccurred, &window,
        [=, &window](QProcess::ProcessError error)
        {
            runLog->appendPlainText(process->errorString());

            if (error == QProcess::FailedToStart)
            {
                restoreUi();
                window.statusBar()->showMessage(
                    "Cannot start calculation");
                spectrum->setText("Cannot start calculation");
            }
        });

    QObject::connect(
        calculate, &QPushButton::clicked, &window,
        [=, &window, &cachedJob]()
        {
            if (process->state() != QProcess::NotRunning)
                return;

            if (n->value() > 6)
            {
                QMessageBox::information(
                    &window, "Test mode",
                    "Use up to 6 spins for this initial test.");
                return;
            }

            QString engine = QDir(
                QCoreApplication::applicationDirPath())
                .absoluteFilePath("../spinspec.exe");

            if (!QFileInfo(engine).isFile())
            {
                QMessageBox::critical(
                    &window, "Engine not found", engine);
                return;
            }

            bool natural = composition->currentIndex() == 1;
            QString mixer = QDir(QCoreApplication::applicationDirPath())
                .absoluteFilePath("SpinSpecIsotopeMix.exe");
            if (natural && !QFileInfo(mixer).isFile())
            {
                QMessageBox::critical(&window, "Isotope mixture helper not found", mixer);
                return;
            }

            QString initialDir = "F:/SpinSpec-results";

            if (!QDir(initialDir).exists())
                initialDir = QDir::currentPath();

            QString root = QFileDialog::getExistingDirectory(
                &window, "Select calculation output directory",
                initialDir);

            if (root.isEmpty())
                return;

            QTemporaryDir job(
                QDir(root).filePath("spinspec-XXXXXX"));

            if (!job.isValid())
            {
                QMessageBox::critical(
                    &window, "Directory error",
                    job.errorString());
                return;
            }

            QString input = QDir(job.path()).filePath("model.set");

            if (!saveModel(false, input))
                return;

            cachedJob.clear();
            rebroaden->setEnabled(false);

            job.setAutoRemove(false);

            process->setWorkingDirectory(job.path());
            if (natural)
            {
                process->setProgram(mixer);
                process->setArguments({"calculate", engine});
            }
            else
            {
                process->setProgram(engine);
                process->setArguments(
                    {"model.set", "spectrum.ssp", "--binary"});
            }

            auto env = QProcessEnvironment::systemEnvironment();
            env.insert("OPENBLAS_NUM_THREADS", "4");
            env.insert("OMP_NUM_THREADS", "4");
            process->setProcessEnvironment(env);

            runLog->clear();
            runLog->appendPlainText("Output: " + job.path());

            spectrum->setText("Calculating spectrum...");
            window.statusBar()->showMessage("Calculating...");

            left->setEnabled(false);
            fileMenu->setEnabled(false);
            windowControls->setEnabled(false);

            process->start();
        });

    QObject::connect(
        rebroaden, &QPushButton::clicked, &window,
        [=, &cachedJob]()
        {
            if (cachedJob.isEmpty() ||
                render->state() != QProcess::NotRunning ||
                process->state() != QProcess::NotRunning)
                return;

            startPreview(cachedJob, width->value());
        });

    auto applyWindowNow = [=, &cachedJob]()
    {
        if (cachedJob.isEmpty() ||
            render->state() != QProcess::NotRunning ||
            process->state() != QProcess::NotRunning)
            return;

        startPreview(cachedJob, width->value());
    };


    width->setKeyboardTracking(false);

    auto *autoPreviewTimer = new QTimer(&window);
    autoPreviewTimer->setSingleShot(true);
    autoPreviewTimer->setInterval(150);

    auto canPreview = [=, &cachedJob]()
    {
        return !cachedJob.isEmpty()
            && left->isEnabled()
            && windowControls->isEnabled()
            && process->state() == QProcess::NotRunning
            && render->state() == QProcess::NotRunning
            && QApplication::activeModalWidget() == nullptr;
    };

    auto requestPreview = [=]()
    {
        if (canPreview())
            autoPreviewTimer->start();
    };

    QObject::connect(
        autoPreviewTimer, &QTimer::timeout,
        &window, [=]()
        {
            if (canPreview())
                applyWindowNow();
        });

    QObject::connect(
        windowMode, &QComboBox::activated,
        &window, [=](int)
        {
            requestPreview();
        });

    QObject::connect(
        width, &QDoubleSpinBox::valueChanged,
        &window, [=](double)
        {
            requestPreview();
        });

    QObject::connect(
        windowCenter, &QDoubleSpinBox::valueChanged,
        &window, [=](double)
        {
            if (windowMode->currentData().toInt() == -2)
                requestPreview();
        });

    QObject::connect(
        windowHalf, &QDoubleSpinBox::valueChanged,
        &window, [=](double)
        {
            if (windowMode->currentData().toInt() != -1)
                requestPreview();
        });

    for (auto *button : {calculate, rebroaden})
    {
        QObject::connect(
            button, &QPushButton::pressed,
            autoPreviewTimer, &QTimer::stop);
    }

    window.statusBar()->showMessage("Ready");
    window.show();

    return app.exec();
}
