#include <QTimer>
#include <QElapsedTimer>
#include <QtWidgets>
#include <cmath>
#include "spectrum_view.h"
#include <QProcess>
#include <QProcessEnvironment>
#include <QTemporaryDir>
#include <QSettings>
#include <QCloseEvent>
#include <QTextCursor>
#include <QtEndian>
#include <cstring>
#include <utility>
#include <QSet>
#include <QStorageInfo>
#include <QStandardItemModel>
#include <QHelpEvent>
#include <QToolTip>
#include "resource_estimate.h"
#include "preview_grid.h"
#include "group_window.h"
#ifdef Q_OS_WIN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

class MainWindow : public QMainWindow
{
public:
    QProcess *calculation = nullptr;
    bool busy = false;

protected:
    void closeEvent(QCloseEvent *event) override
    {
        if (busy || (calculation &&
            calculation->state() != QProcess::NotRunning))
        {
            QMessageBox::information(
                this, "Calculation running",
                "Cancel or finish the current operation first.");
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
#include "model_library.h"
#include <QStandardPaths>
#include <QTemporaryFile>

// Portable packages keep every executable next to the GUI. Retain
// compatibility with the existing build/desktop-gui development layout.
static QString numericalTool(const QString &name)
{
    const QDir bin(QCoreApplication::applicationDirPath());
    const QString installed = bin.absoluteFilePath(name);
    if (QFileInfo(installed).isFile())
        return installed;
    return bin.absoluteFilePath("../" + name);
}

// A compact presentation of the symmetric coupling matrix.
// Format only the painted value: EditRole and the model retain the
// original precision, including values loaded from a .set file.
class CompactCouplingDelegate : public QStyledItemDelegate
{
public:
    explicit CompactCouplingDelegate(QObject *parent)
        : QStyledItemDelegate(parent) {}

    QWidget *createEditor(QWidget *parent, const QStyleOptionViewItem &option,
                          const QModelIndex &index) const override
    {
        QWidget *editor = QStyledItemDelegate::createEditor(parent,option,index);
        if (auto *line = qobject_cast<QLineEdit *>(editor))
            line->setAlignment(Qt::AlignCenter);
        return editor;
    }

    bool helpEvent(QHelpEvent *event, QAbstractItemView *view,
                   const QStyleOptionViewItem &option,
                   const QModelIndex &index) override
    {
        if (event && event->type() == QEvent::ToolTip && index.isValid() &&
            index.row() != index.column()) {
            QString text = QString("J(%1,%2) = %3 Hz")
                .arg(index.row()).arg(index.column())
                .arg(index.data(Qt::EditRole).toString());
            if (index.row() > index.column())
                text += "\nMirrored value; edit the upper triangle.";
            QToolTip::showText(event->globalPos(),text,view);
            return true;
        }
        return QStyledItemDelegate::helpEvent(event,view,option,index);
    }

protected:
    void initStyleOption(QStyleOptionViewItem *option,
                         const QModelIndex &index) const override
    {
        QStyledItemDelegate::initStyleOption(option,index);
        option->displayAlignment = Qt::AlignCenter;

        QString raw = index.data(Qt::EditRole).toString().trimmed();
        raw.replace(',', '.');
        bool ok = false;
        const double value = raw.toDouble(&ok);
        const bool numeric = ok && std::isfinite(value);
        if (numeric) {
            // Four significant digits, without trailing zeros. Scientific
            // notation is used only if a small decimal does not fit.
            QString label = QString::number(value == 0 ? 0.0 : value,'g',4);
            const int available = option->rect.width()-8;
            if (value != 0 && available > 0 &&
                option->fontMetrics.horizontalAdvance(label) > available) {
                QString scientific = QString::number(value,'e',3);
                const int pos = scientific.indexOf('e');
                if (pos > 0) {
                    QString mantissa = scientific.left(pos);
                    while (mantissa.endsWith('0'))
                        mantissa.chop(1);
                    if (mantissa.endsWith('.'))
                        mantissa.chop(1);
                    const int exponent = scientific.mid(pos+1).toInt();
                    scientific = mantissa + "e" + QString::number(exponent);
                    if (option->fontMetrics.horizontalAdvance(scientific) <
                        option->fontMetrics.horizontalAdvance(label))
                        label = scientific;
                }
            }
            option->text = label;
        }

        // Keep the mirror readable but subordinate to the editable half.
        // Use the active palette so the distinction also works in dark themes.
        const bool mirror = index.row() >= index.column();
        if (mirror)
            option->backgroundBrush = option->palette.brush(QPalette::AlternateBase);
        if (mirror || (numeric && value == 0.0)) {
            const QColor fg = option->palette.color(QPalette::Text);
            const QColor bg = option->palette.color(mirror ?
                QPalette::AlternateBase : QPalette::Base);
            const QColor muted((fg.red()*6+bg.red()*4)/10,
                               (fg.green()*6+bg.green()*4)/10,
                               (fg.blue()*6+bg.blue()*4)/10);
            option->palette.setColor(QPalette::Text,muted);
        }
    }
};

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

    auto *groupResolved = new QCheckBox("Calculate group components");
    groupResolved->setToolTip(
        "One diagonalization, followed by the total and each observer group. "
        "Group curves and signed interference share one intensity scale. "
        "Currently available for fully enriched models only.");
    form->addRow(groupResolved);
    QObject::connect(composition, &QComboBox::currentIndexChanged,
        &window, [=](int index) {
            if (index != 0)
                groupResolved->setChecked(false);
            groupResolved->setEnabled(index == 0);
        });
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
    matrix->setItemDelegate(new CompactCouplingDelegate(matrix));
    const QFontMetrics matrixFont = matrix->fontMetrics();
    auto *jHeader = matrix->horizontalHeader();
    jHeader->setSectionResizeMode(QHeaderView::Interactive);
    jHeader->setMinimumSectionSize(36);
    jHeader->setDefaultSectionSize(
        std::max(52,matrixFont.horizontalAdvance("-0.1234")+8));
    jHeader->setStretchLastSection(false);

    auto *jRows = matrix->verticalHeader();
    jRows->setSectionResizeMode(QHeaderView::Fixed);
    jRows->setDefaultSectionSize(std::max(23,matrixFont.height()+6));

    matrix->setHorizontalScrollMode(QAbstractItemView::ScrollPerPixel);
    matrix->setVerticalScrollMode(QAbstractItemView::ScrollPerPixel);
    matrix->setToolTip(
        "J couplings in Hz. Edit the upper triangle; the lower half is mirrored. "
        "Four significant digits are shown; hover or edit for the original value. "
        "Drag column header boundaries to adjust the width.");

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

    QString cachedJob;
    QString cachedPhysicsKey;

    auto readModelCell = [](QTableWidget *table, int row, int col, double &value)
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

    // Only parameters that affect transition frequencies, strengths or
    // requested observer channels belong to the calculation identity.
    // Numeric comparison is independent of formatting/trailing zeros.
    auto physicsKey = [=]() -> QString
    {
        QStringList values{
            QString::number(n->value()),
            QString::number(composition->currentIndex()),
            QString::number(int(groupResolved->isChecked()))
        };
        auto append = [&](double value) {
            values.append(QString::number(value == 0 ? 0.0 : value,'g',17));
        };
        append(field->value());
        for (int i = 0; i < n->value(); ++i) {
            double value;
            if (!readModelCell(spins,i,0,value))
                return {};
            append(value);
            if (!readModelCell(spins,i,1,value))
                return {};
            append(value);
            for (int j = i+1; j < n->value(); ++j) {
                if (!readModelCell(matrix,i,j,value))
                    return {};
                append(value);
            }
        }
        return values.join('|');
    };

    auto updateCalculateLabel = [=, &cachedJob]() {
        bool cached = !cachedJob.isEmpty();
        calculate->setText(cached ? "Update spectrum" : "Calculate spectrum");
        calculate->setToolTip(cached
            ? "Reuse saved transitions; no diagonalization."
            : "Calculate energy levels and transition strengths for the current model.");
    };
    updateCalculateLabel();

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
    auto *saveImage = new QPushButton("Save image...");
    saveImage->setEnabled(false);
    windowLayout->addWidget(saveImage, 0, 4);
    windowLayout->addWidget(new QLabel("Center (Hz):"), 1, 0);
    windowLayout->addWidget(windowCenter, 1, 1);
    windowLayout->addWidget(new QLabel("Half-width (Hz):"), 1, 2);
    windowLayout->addWidget(windowHalf, 1, 3);
    windowLayout->setColumnStretch(1, 1);
    windowLayout->setColumnStretch(3, 1);

    // Rendering identity excludes zoom, pan within the loaded data,
    // and the visibility of already calculated curves.
    auto plotKey = [=]() -> QString {
        const int mode = windowMode->currentData().toInt();
        QStringList values{
            QString::number(width->value(),'g',17),
            QString::number(mode)
        };
        if (mode != -1) {
            values.append(QString::number(windowHalf->value(),'g',17));
            values.append(QString::number(windowCenter->value(),'g',17));
        }
        return values.join('|');
    };

    auto refreshWindowControls = [=]()
    {
        int mode = windowMode->currentData().toInt();
        windowCenter->setEnabled(mode != -1);
        windowCenter->setReadOnly(mode != -2);
        windowHalf->setEnabled(mode != -1);

    };

    // Refit on every explicit group selection, including reselecting
    // the current group. Do not carry over the last manual half-width.
    auto fitGroupWindow = [=]() {
        if (windowMode->currentData().toInt()<0)
            return;
        const auto raw=windowMode->currentData(Qt::UserRole+2).toPointF();
        auto r=ssgroupwindow::padded({raw.x(),raw.y()},width->value());
        if (!r.valid() || r.hi<=r.lo)
            return;
        const double half=(r.hi-r.lo)/2.0;
        const double center=r.lo+half;
        QSignalBlocker a(windowCenter), b(windowHalf);
        windowCenter->setValue(center);
        windowHalf->setValue(std::clamp(half,windowHalf->minimum(),windowHalf->maximum()));
    };

    QObject::connect(windowMode, &QComboBox::currentIndexChanged,
        &window, [=](int) { refreshWindowControls(); });
    refreshWindowControls();
    windowControls->setEnabled(false);

    auto *componentBar = new QWidget;
    auto *componentLayout = new QGridLayout(componentBar);
    componentLayout->setContentsMargins(5, 0, 5, 2);
    componentBar->hide();

    // The legend controls only visibility of already loaded curves.
    // Toggling a checkbox never launches the engine or the renderer.
    auto rebuildComponents = [=](const QStringList &labels,
                                 const QList<QColor> &colors)
    {
        while (auto *item = componentLayout->takeAt(0)) {
            delete item->widget();
            delete item;
        }
        if (labels.isEmpty()) {
            componentBar->hide();
            return;
        }

        auto addComponent = [=](int index, const QString &label,
                                const QColor &color, const QString &tip)
        {
            auto *box = new QCheckBox(label, componentBar);
            box->setStyleSheet("QCheckBox { color: " + color.name() + "; }");
            box->setToolTip(tip);
            box->setChecked(spectrum->isComponentVisible(index));
            componentLayout->addWidget(box, index/3, index%3);
            QObject::connect(box, &QCheckBox::toggled, spectrum,
                [=](bool visible) {
                    spectrum->setComponentVisible(index, visible);
                });
        };

        addComponent(0, "Total", QColor(35,35,35),
                     "Coherent total observer spectrum");
        for (int g = 0; g < labels.size(); ++g)
            addComponent(g+1, labels[g], colors[g],
                         "Contribution of this observer group on the common intensity scale");
        addComponent(int(labels.size())+1, "Interference", QColor(145,45,165),
                     "Total minus the sum of all group spectra (signed)");
        componentBar->show();
    };

    // Separate activity indicators: the quantum calculation may be
    // skipped while the spectrum is rendered from cached transitions.
    // Unknown-duration work uses a busy bar, not a guessed percentage.
    enum class Phase { Idle, Busy, Done, Failed };
    auto *progressPanel = new QWidget;
    auto *progressLayout = new QGridLayout(progressPanel);
    progressLayout->setContentsMargins(5,2,5,2);
    progressLayout->setHorizontalSpacing(8);
    progressLayout->setVerticalSpacing(3);

    auto addProgressRow = [=](int row, const QString &name) {
        auto *title = new QLabel(name);
        auto *bar = new QProgressBar;
        bar->setAccessibleName(name);
        bar->setTextVisible(false);
        bar->setRange(0,1);
        bar->setValue(0);
        bar->setFixedHeight(12);
        bar->setMinimumWidth(80);
        auto *detail = new QLabel;
        detail->setSizePolicy(QSizePolicy::Ignored,QSizePolicy::Preferred);
        progressLayout->addWidget(title,row,0);
        progressLayout->addWidget(bar,row,1);
        progressLayout->addWidget(detail,row,2);
        return std::make_pair(bar,detail);
    };
    const auto quantumRow = addProgressRow(0,"Quantum calculation");
    const auto graphRow = addProgressRow(1,"Spectrum rendering");
    auto *cancelButton = new QPushButton("Cancel");
    cancelButton->setEnabled(false);
    progressLayout->addWidget(cancelButton,0,3,2,1);
    progressLayout->setColumnStretch(1,1);
    progressLayout->setColumnStretch(2,2);

    auto setPhase = [](QProgressBar *bar, QLabel *detail,
                       Phase state, const QString &message) {
        if (state == Phase::Busy) {
            if (bar->minimum() != 0 || bar->maximum() != 0)
                bar->setRange(0,0);
        } else {
            bar->setRange(0,1);
            bar->setValue(state == Phase::Done ? 1 : 0);
        }
        detail->setText(message);
        detail->setToolTip(message);
        bar->setToolTip(message);
        bar->setAccessibleDescription(message);
    };
    auto quantumStatus = [=](Phase state, const QString &message) {
        setPhase(quantumRow.first,quantumRow.second,state,message);
    };
    auto graphStatus = [=](Phase state, const QString &message) {
        setPhase(graphRow.first,graphRow.second,state,message);
    };
    quantumStatus(Phase::Idle,"Not calculated");
    graphStatus(Phase::Idle,"Waiting for transitions");

    plotLayout->addWidget(windowControls);
    plotLayout->addWidget(progressPanel);
    plotLayout->addWidget(componentBar);
    plotLayout->addWidget(spectrum, 1);
    right->addWidget(plotPanel);
    right->addWidget(runLog);
    right->setSizes({560, 200});
    right->setStretchFactor(0, 1);

    splitter->addWidget(right);
    splitter->setSizes({460, 820});
    splitter->setStretchFactor(1, 1);



    auto invalidateSpectrum = [=, &cachedJob, &cachedPhysicsKey, &window]()
    {
        if (cachedJob.isEmpty() || physicsKey() == cachedPhysicsKey)
            return;

        cachedJob.clear();
        cachedPhysicsKey.clear();
        updateCalculateLabel();
        windowControls->setEnabled(false);
        componentBar->hide();
        saveImage->setEnabled(false);

        spectrum->setText(
            "Spin system changed.\nCalculate spectrum again.");
        quantumStatus(Phase::Idle,"New calculation required");
        graphStatus(Phase::Idle,"Waiting for transitions");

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
        groupResolved, &QCheckBox::toggled,
        &window, invalidateSpectrum);

    QObject::connect(
        field, &QDoubleSpinBox::valueChanged,
        &window, invalidateSpectrum);

    QObject::connect(
        spins, &QTableWidget::cellChanged,
        &window, [=](int, int col) {
            if (col < 2)
                invalidateSpectrum();
        });

    QObject::connect(
        matrix, &QTableWidget::cellChanged,
        &window, [=](int i, int j) {
            if (i < j)
                invalidateSpectrum();
        });

    QObject::connect(
        width, &QDoubleSpinBox::valueChanged, &window,
        [=, &cachedJob, &window](double)
        {
            if (!cachedJob.isEmpty())
                window.statusBar()->showMessage(
                    "Linewidth changed. Updating cached spectrum...");
        });

    SSSet loadedSet{};
    QString loadedPath;

    auto *fileMenu = window.menuBar()->addMenu("&File");
    auto *libraryMenu = window.menuBar()->addMenu("&Library");
    auto *settingsMenu = window.menuBar()->addMenu("&Settings");

    // Keep the output root outside the model, in per-user settings.
    // Preserve the established F: directory when it exists; never
    // silently redirect a potentially large calculation to another disk.
    auto *preferences = new QSettings("SpinSpec", "SpinSpecDesktop", &window);
    const QString libraryKey = "models/directory";
    const QString documents = QStandardPaths::writableLocation(QStandardPaths::DocumentsLocation);
    const QString defaultLibrary = QDir(documents.isEmpty() ? QDir::homePath() : documents)
        .filePath("SpinSpec/Models");
    auto libraryRoot = [=]() {
        return preferences->value(libraryKey,defaultLibrary).toString();
    };
    auto *chooseLibrary = settingsMenu->addAction("Model library directory...");
    QObject::connect(chooseLibrary,&QAction::triggered,&window,[=,&window]() {
        QString initial = libraryRoot();
        if (!QFileInfo(initial).isDir())
            initial = QDir::homePath();
        const QString path = QFileDialog::getExistingDirectory(
            &window,"Personal model library",initial);
        if (path.isEmpty())
            return;
        QTemporaryFile probe(QDir(path).filePath(".spinspec-probe-XXXXXX"));
        if (!probe.open()) {
            QMessageBox::warning(&window,"Library directory",probe.errorString());
            return;
        }
        preferences->setValue(libraryKey,QDir(path).absolutePath());
        preferences->sync();
        if (preferences->status() != QSettings::NoError) {
            QMessageBox::warning(&window,"Settings",
                "Cannot save the library directory permanently.");
            return;
        }
        window.statusBar()->showMessage("Model library: "+QDir::toNativeSeparators(path));
    });
    const QString outputKey = "calculation/outputDirectory";
    const QString defaultRoot = QDir("F:/SpinSpec-results").exists()
        ? QString("F:/SpinSpec-results") : QString();
    auto outputRoot = [=]() {
        return preferences->value(outputKey, defaultRoot).toString();
    };

    auto *currentOutput = settingsMenu->addAction(QString());
    currentOutput->setEnabled(false);
    auto *chooseOutput = settingsMenu->addAction("Calculation output directory...");
    QObject::connect(settingsMenu, &QMenu::aboutToShow, &window, [=]() {
        QString root = outputRoot();
        QString label = root.isEmpty() ? QString("Not configured") :
            QDir::toNativeSeparators(root);
        if (!root.isEmpty() && !QFileInfo(root).isDir())
            label += " (unavailable)";
        label.replace("&", "&&");
        currentOutput->setText("Current: " + label);
    });
    QObject::connect(chooseOutput, &QAction::triggered, &window, [=, &window]() {
        QString initial = outputRoot();
        if (initial.isEmpty() || !QFileInfo(initial).isDir())
            initial = QDir::homePath();

        const QString selected = QFileDialog::getExistingDirectory(
            &window, "Calculation output directory", initial);
        if (selected.isEmpty())
            return;

        const QString root = QDir::cleanPath(QDir(selected).absolutePath());
        // Verify actual ability to create a job directory, not only
        // advertised filesystem permissions. Remove only this probe.
        QTemporaryDir probe(QDir(root).filePath(".spinspec-probe-XXXXXX"));
        if (!probe.isValid()) {
            QMessageBox::warning(&window, "Output directory unavailable",
                QDir::toNativeSeparators(root) + "\n" + probe.errorString());
            return;
        }

        preferences->setValue(outputKey, root);
        preferences->sync();
        if (preferences->status() != QSettings::NoError) {
            QMessageBox::warning(&window, "Settings",
                "Cannot save the output directory permanently.");
            return;
        }
        window.statusBar()->showMessage(
            "Calculation output: " + QDir::toNativeSeparators(root));
    });

    // Complete the image-export controls for the shared plot renderer.
    QObject::connect(saveImage, &QPushButton::clicked, &window,
        [=, &window, &cachedJob]() {
            if (!spectrum->hasSpectrum())
                return;
            QFileDialog dialog(&window, "Save spectrum image");
            dialog.setAcceptMode(QFileDialog::AcceptSave);
            dialog.setNameFilters({"SVG vector image (*.svg)", "PNG raster image (*.png)"});
            dialog.selectNameFilter("SVG vector image (*.svg)");
            dialog.setDefaultSuffix("svg");
            dialog.setDirectory(cachedJob.isEmpty() ? QDir::homePath() : cachedJob);
            dialog.selectFile("spectrum");
            QObject::connect(&dialog, &QFileDialog::filterSelected, &dialog,
                [&dialog](const QString &filter) {
                    dialog.setDefaultSuffix(filter.startsWith("PNG") ? "png" : "svg");
                });
            if (dialog.exec() != QDialog::Accepted || dialog.selectedFiles().isEmpty())
                return;
            const QString path = dialog.selectedFiles().first();
            const QString suffix = QFileInfo(path).suffix().toLower();
            if (suffix != "svg" && suffix != "png") {
                QMessageBox::warning(&window, "Image export",
                    "Use the .svg or .png filename extension.");
                return;
            }
            const QString error = spectrum->savePlot(path, suffix == "svg");
            if (!error.isEmpty())
                QMessageBox::warning(&window, "Image export failed", error);
            else
                window.statusBar()->showMessage("Image saved: " +
                    QDir::toNativeSeparators(path));
        });

    auto *openAction = fileMenu->addAction("&Open...");
    openAction->setShortcut(QKeySequence::Open);

    auto loadModel = [=,&window,&loadedSet,&loadedPath](const QString &path) -> bool
        {
            if (path.isEmpty())
                return false;

            // Read both Qt resources and native paths through QFile.
            // Keep the existing C SET parser as the format authority.
            QFile source(path);
            if (!source.open(QIODevice::ReadOnly)) {
                QMessageBox::warning(&window,"Cannot open model",source.errorString());
                return false;
            }
            if (source.size() > 1024*1024) {
                QMessageBox::warning(&window,"Cannot open model","SET file exceeds 1 MiB.");
                return false;
            }
            const QByteArray contents = source.readAll();
            QTemporaryFile temporary;
            if (source.error() != QFileDevice::NoError ||
                !temporary.open() ||
                temporary.write(contents) != contents.size() || !temporary.flush()) {
                QMessageBox::warning(&window,"Cannot open model",
                    "Cannot prepare SET data for parsing.");
                return false;
            }
            const QString parsePath = temporary.fileName();
            temporary.close();
            SSSet s{};
            char error[2048] = {};

            QByteArray nativePath = QFile::encodeName(parsePath);

            if (ss_set_read(nativePath.constData(),
                            &s, error, sizeof(error)) != 0)
            {
                QMessageBox::critical(
                    &window, "Cannot open model",
                    QString::fromLocal8Bit(error));
                return false;
            }

            if (s.field_sweep)
            {
                QMessageBox::warning(
                    &window, "Field sweep",
                    "Field sweeps are not supported "
                    "by this GUI yet.");
                return false;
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
                return false;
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
            return true;
        };

    QObject::connect(openAction,&QAction::triggered,&window,
        [=,&window,&loadedPath]() {
            const QString initial = loadedPath.isEmpty() || loadedPath.startsWith(":/")
                ? libraryRoot() : QFileInfo(loadedPath).absolutePath();
            loadModel(QFileDialog::getOpenFileName(&window,"Open spin system",
                QFileInfo(initial).isDir() ? initial : QDir::homePath(),
                "SpinSpec models (*.set);;All files (*)"));
        });
    auto *openLibrary = libraryMenu->addAction("Open from library...");
    QObject::connect(openLibrary,&QAction::triggered,&window,[=,&window]() {
        if (loadModel(ssChooseLibraryModel(&window,libraryRoot()))) {
            windowMode->setCurrentIndex(0);
            calculate->click();
        }
    });

    auto saveModel = [=, &window, &loadedSet, &loadedPath]
                     (bool saveAs,
                      const QString &snapshotPath = QString(),
                      const QString &personalPath = QString()) -> bool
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

        const auto &readCell = readModelCell;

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

        QString path = !snapshotPath.isEmpty() ? snapshotPath :
            !personalPath.isEmpty() ? personalPath : loadedPath;

        if (snapshotPath.isEmpty() && personalPath.isEmpty() &&
            (saveAs || path.isEmpty() || path.startsWith(":/")))
        {
            QFileDialog dialog(
                &window,
                "Save spin system",
                path.isEmpty() || path.startsWith(":/")
                    ? QDir(QFileInfo(libraryRoot()).isDir() ? libraryRoot() :
                           QDir::homePath()).filePath(path.isEmpty() ? "model.set" :
                               QFileInfo(path).fileName())
                    : path,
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

        if (!personalPath.isEmpty()) {
            const QByteArray title = QFileInfo(personalPath).completeBaseName().toUtf8();
            std::memset(s.title,0,sizeof(s.title));
            std::memcpy(s.title,title.constData(),
                std::min<size_t>(size_t(title.size()),sizeof(s.title)-1));
        }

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

    auto *saveLibrary = libraryMenu->addAction("Save to my library...");
    QObject::connect(saveLibrary,&QAction::triggered,&window,
        [=,&window,&loadedPath]() {
            QString root = libraryRoot();
            if (root.isEmpty() || !QDir().mkpath(root)) {
                QMessageBox::warning(&window,"Model library",
                    "Cannot create the personal model directory. Check Settings.");
                return;
            }
            bool ok = false;
            QString name = QInputDialog::getText(&window,"Save to my library",
                "Model name:",QLineEdit::Normal,
                loadedPath.isEmpty() ? QString("My model") :
                    QFileInfo(loadedPath).completeBaseName(),&ok);
            if (!ok)
                return;
            name = name.trimmed();
            if (name.endsWith(".set",Qt::CaseInsensitive))
                name.chop(4);
            if (!ssValidModelName(name)) {
                QMessageBox::warning(&window,"Invalid model name",
                    "Use a valid filename without path separators.");
                return;
            }
            const QString path = QDir(root).filePath(name+".set");
            if (QFileInfo::exists(path) &&
                QMessageBox::question(&window,"Replace model",
                    "Replace the existing personal model?",
                    QMessageBox::Yes|QMessageBox::No,QMessageBox::No)
                    != QMessageBox::Yes)
                return;
            saveModel(false,QString(),path);
        });

    fileMenu->addSeparator();

    auto *exitAction = fileMenu->addAction("E&xit");

    QObject::connect(
        exitAction, &QAction::triggered,
        &window, &QWidget::close);


    // Wall-clock profiling of the complete user-facing calculation.
    // Engine-reported time does not include process startup, file
    // preparation, spectrum rendering or loading the plot into Qt.
    struct CalculationTiming {
        QElapsedTimer overall;
        QElapsedTimer engine;
        QElapsedTimer preview;
        QElapsedTimer child;
    } timing;
    auto *timings = &timing;
    auto logTime = [=](const QString &stage, const QElapsedTimer &timer) {
        if (timer.isValid())
            runLog->appendPlainText(QString("[Timing] %1: %2 s")
                .arg(stage).arg(timer.elapsed()/1000.0,0,'f',3));
    };

    auto *process = new QProcess(&window);
    window.calculation = process;

    process->setProcessChannelMode(QProcess::MergedChannels);

    // The engine already reports real stage boundaries and completed
    // sectors. Read complete lines even if QProcess splits a message.
    // This does not depend on a new engine binary.
    QByteArray enginePending;
    auto appendOutput = [=, &enginePending]()
    {
        const QByteArray bytes = process->readAllStandardOutput();
        runLog->moveCursor(QTextCursor::End);
        runLog->insertPlainText(QString::fromLocal8Bit(bytes));
        runLog->ensureCursorVisible();

        enginePending.append(bytes);
        qsizetype start = 0;
        qsizetype end;
        while ((end = enginePending.indexOf('\n',start)) >= 0) {
            const QString line = QString::fromLocal8Bit(
                enginePending.mid(start,end-start)).trimmed();
            start = end+1;
            QString stage;
            if (line.startsWith("Component 1: magnetic isotope")) {
                process->setProperty("progressIsotopologue","Isotopologue 1/2");
                stage = "Starting";
            } else if (line.startsWith("Component 2: spin-zero isotope")) {
                process->setProperty("progressIsotopologue","Isotopologue 2/2");
                stage = "Starting";
            } else if (line == "Diagonalization:") {
                stage = "Diagonalizing Hamiltonian";
            } else if (line.startsWith("Sector ") && line.contains("dim=")) {
                stage = "Diagonalization: " +
                    line.section(':',0,0).simplified() + " complete";
            } else if (line.startsWith("Energy blocks:")) {
                stage = "Preparing transitions";
            } else if (line.startsWith("Calculating observer group ")) {
                bool ok = false;
                const int group = line.section(' ',3,3)
                    .section('.',0,0).toInt(&ok);
                const int count = process->property("groupCount").toInt();
                if (ok && group >= 0 && group < count)
                    stage = QString("Observer group %1 / %2").arg(group+1).arg(count);
                else
                    stage = "Calculating observer group";
            } else if (line.startsWith("Calculating transitions")) {
                stage = process->property("groupCount").toInt() > 0
                    ? QString("Total observer spectrum")
                    : QString("Calculating transition amplitudes");
            } else if (line.startsWith("Merging and exporting")) {
                stage = "Merging and exporting transitions";
            }
            if (!stage.isEmpty() && !process->property("cancelRequested").toBool()) {
                const QString prefix =
                    process->property("progressIsotopologue").toString();
                quantumStatus(Phase::Busy,
                    prefix.isEmpty() ? stage : prefix + ": " + stage);
            }
        }
        if (start)
            enginePending.remove(0,start);
    };

    QObject::connect(
        process, &QProcess::readyReadStandardOutput,
        &window, appendOutput);

    auto restoreUi = [=, &cachedJob, &window]()
    {
        window.busy=false;
        cancelButton->setEnabled(false);
        cancelButton->setText("Cancel");
        left->setEnabled(true);
        fileMenu->setEnabled(true);
        libraryMenu->setEnabled(true);
        settingsMenu->setEnabled(true);
        updateCalculateLabel();
        windowControls->setEnabled(!cachedJob.isEmpty());
        componentBar->setEnabled(!cachedJob.isEmpty());
    };


    auto *render = new QProcess(&window);
    render->setProcessChannelMode(QProcess::MergedChannels);

    // The marker is also the cancellation protocol for the isotope
    // helper. Never kill that wrapper before it has reaped its child.
    QObject::connect(cancelButton,&QPushButton::clicked,&window,[=,&window]() {
        if (!window.busy || !window.calculation)
            return;
        QProcess *target=window.calculation;
        const bool quantum=target==process;
        if (target->property("cancelRequested").toBool())
            return;
        const QString marker=QDir(target->workingDirectory()).filePath(
            quantum ? "calculation-cancelled.txt" : "render-cancelled.txt");
        QSaveFile file(marker);
        const QByteArray note="Cancelled by user. Outputs from this operation may be incomplete.\n";
        if (!file.open(QIODevice::WriteOnly) ||
            file.write(note)!=note.size() || !file.commit()) {
            window.statusBar()->showMessage("Cannot write cancellation marker; operation continues.");
            return;
        }
        target->setProperty("cancelRequested",true);
        cancelButton->setEnabled(false);
        cancelButton->setText("Cancelling...");
        if (quantum)
            quantumStatus(Phase::Busy,"Stopping calculation");
        else
            graphStatus(Phase::Busy,"Stopping rendering");
        runLog->appendPlainText("Cancellation requested: "+marker);
        if (target->state()!=QProcess::NotRunning &&
            QFileInfo(target->program()).fileName().compare(
                "SpinSpecIsotopeMix.exe",Qt::CaseInsensitive)!=0)
            target->kill();
    });

    // Poll only during synchronous import/range scanning, when the
    // event loop would otherwise be blocked. All model controls and
    // menus are disabled and closeEvent rejects closing while busy.
    QElapsedTimer eventPoll;
    auto *pollTimer=&eventPoll;
    auto checkRenderCancel=[=]() {
        if (!pollTimer->isValid() || pollTimer->elapsed()>=50) {
            QCoreApplication::processEvents(QEventLoop::AllEvents,5);
            pollTimer->start();
        }
        return render->property("cancelRequested").toBool();
    };

    auto launchRender = [=](const QString &program, const QStringList &args)
    {
        timings->child.start();
        render->start(program,args);
    };

    auto *autoPreviewTimer = new QTimer(&window);
    autoPreviewTimer->setSingleShot(true);
    autoPreviewTimer->setInterval(150);

    auto previewCurrent = [=, &cachedJob]() {
        return !cachedJob.isEmpty() && spectrum->hasSpectrum()
            && render->property("displayedJob").toString() == cachedJob
            && render->property("displayedPlotKey").toString() == plotKey();
    };

    auto renderLog = [=]()
    {
        runLog->moveCursor(QTextCursor::End);
        runLog->insertPlainText(
            QString::fromLocal8Bit(render->readAllStandardOutput()));
        runLog->ensureCursorVisible();
    };

    auto finishPreview = [=, &window](const QString &message, bool ok)
    {
        const bool cancelled=render->property("cancelRequested").toBool();
        restoreUi();
        window.calculation = process;

        const QString elapsed = QString::number(
            timings->preview.isValid() ? timings->preview.elapsed()/1000.0 : 0.0,
            'f',3);
        graphStatus(cancelled ? Phase::Idle : ok ? Phase::Done : Phase::Failed,
                    cancelled ? QString("Cancelled; transitions retained") :
                    ok ? QString("Ready (%1 s)").arg(elapsed) :
                         QString("Rendering failed"));
        logTime(cancelled ? "Preview cancelled" : "Preview total",timings->preview);
        timings->preview.invalidate();
        logTime(cancelled ? "Total to cancellation" :
                ok ? "Total to plot ready" : "Total to preview failure",
                timings->overall);
        timings->overall.invalidate();

        if (cancelled)
            runLog->appendPlainText("Rendering cancelled. Completed SSP files retained.");
        if (!ok &&
            render->property("retainSpectrum").toBool() &&
            spectrum->hasSpectrum())
        {
            window.statusBar()->showMessage(
                message + " (previous spectrum retained)");
            return;
        }

        if (!ok) {
            componentBar->hide();
            saveImage->setEnabled(false);
            spectrum->setText(
                "Calculation completed\n\nPreview unavailable:\n" + message);
        }

        window.statusBar()->showMessage(message);
    };

    QObject::connect(
        render, &QProcess::readyReadStandardOutput,
        &window, renderLog);

    // A grouped preview renders the total and all group SSP files
    // sequentially, using exactly the same local window specification.
    auto launchGroupChannel = [=](int index)
    {
        const auto inputs = render->property("groupInputs").toStringList();
        const auto outputs = render->property("groupOutputs").toStringList();
        QStringList args{inputs.at(index)};
        args.append(render->property("groupWindowArgs").toStringList());
        args.append(outputs.at(index));
        if (render->property("overview").toBool())
            args.append("--overview");
        render->setProperty("groupIndex", index);
        graphStatus(Phase::Busy,QString("Component %1 / %2")
                    .arg(index+1).arg(inputs.size()));
        runLog->appendPlainText(
            QString("Rendering component %1/%2").arg(index+1).arg(inputs.size()));
        launchRender(render->property("groupReader").toString(), args);
    };

    QObject::connect(
        render, &QProcess::finished, &window,
        [=](int code, QProcess::ExitStatus status)
        {
            renderLog();
            QString stage = QFileInfo(render->program()).fileName();
            if (render->property("stage").toInt() == 3)
                stage += QString(" (channel %1)")
                    .arg(render->property("groupIndex").toInt()+1);
            logTime(stage + " wall time",timings->child);
            timings->child.invalidate();

            if (render->property("cancelRequested").toBool()) {
                finishPreview("Rendering cancelled",false);
                return;
            }
            if (code != 0 || status != QProcess::NormalExit)
            {
                finishPreview("Spectrum processing failed", false);
                return;
            }

            const bool grouped = render->property("stage").toInt() == 3;
            if (grouped) {
                int next = render->property("groupIndex").toInt() + 1;
                if (next < render->property("groupInputs").toStringList().size()) {
                    launchGroupChannel(next);
                    return;
                }
            }

            QString path = QDir(render->workingDirectory())
                .filePath("spectrum.csv");

            double fwhm =
                render->property("fwhm").toDouble();

            const bool overview = render->property("overview").toBool();
            double scale = overview ? 1.0 : std::acos(-1.0)*fwhm/2.0;

            QStringList labels;
            QList<QColor> colors;
            bool ok = false;
            graphStatus(Phase::Busy,"Loading curves into plot");
            QElapsedTimer importTimer;
            importTimer.start();

            if (grouped) {
                auto paths = render->property("groupOutputs").toStringList();
                labels = render->property("groupLabels").toStringList();
                for (const auto &name : render->property("groupColors").toStringList())
                    colors.append(QColor(name));

                if (paths.size() == labels.size()+1 && !labels.isEmpty()) {
                    paths.removeFirst(); // first file is the total
                    ok = spectrum->loadGroupCsv(
                        path, paths, labels, colors,
                        render->property("keepZoom").toBool(), scale,
                        render->property("preservePanY").toBool(),checkRenderCancel);
                }
            } else {
                ok = spectrum->loadCsv(
                    path, render->property("keepZoom").toBool(), scale,
                    render->property("preservePanY").toBool(),checkRenderCancel);
            }

            logTime("Qt CSV import and component assembly",importTimer);

            if (ok)
                runLog->appendPlainText(
                    overview ? "Display: integrated AC strength per bin" :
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
                render->setProperty("displayedJob",render->property("requestJob"));
                render->setProperty("displayedPlotKey",render->property("requestPlotKey"));
                render->setProperty("displayedOverview",overview);
                spectrum->setOverview(overview);
                spectrum->setWindowPanEnabled(true);
                rebuildComponents(labels, colors);
                saveImage->setEnabled(true);
                if (grouped)
                    runLog->appendPlainText(
                        "Group grids verified; signed interference calculated. "
                        "AC only, common normalization.");
            }

            finishPreview(
                render->property("cancelRequested").toBool() ? "Rendering cancelled" :
                ok ? "Spectrum displayed" : "Cannot read spectrum or component grids", ok);
        });

    QObject::connect(
        render, &QProcess::errorOccurred, &window,
        [=](QProcess::ProcessError error)
        {
            if (error == QProcess::FailedToStart) {
                logTime("Renderer failed to start",timings->child);
                timings->child.invalidate();
                finishPreview(render->errorString(), false);
            } else if (error == QProcess::Crashed &&
                       !render->property("cancelRequested").toBool()) {
                runLog->appendPlainText(render->errorString());
            }
        });

    auto startPreview = [=, &window](
        const QString &jobDir, double requestedFwhm, bool fromPan = false)
    {
        render->setProperty("cancelRequested",false);
        window.busy=true;
        window.calculation=render;
        // Always use a fresh preview directory, even for the initial
        // render. Never mark the successfully calculated SSP as cancelled.
        QTemporaryDir preview(QDir(jobDir).filePath("preview-XXXXXX"));
        render->setProperty("retainSpectrum",spectrum->hasSpectrum());
        if (!preview.isValid()) {
            finishPreview(preview.errorString(),false);
            return;
        }
        const QString previewDir=preview.path();
        preview.setAutoRemove(false);
        render->setWorkingDirectory(previewDir);
        cancelButton->setEnabled(true);
        cancelButton->setText("Cancel rendering");
        left->setEnabled(false);
        fileMenu->setEnabled(false);
        libraryMenu->setEnabled(false);
        settingsMenu->setEnabled(false);
        windowControls->setEnabled(false);
        componentBar->setEnabled(false);
        pollTimer->invalidate();
        render->setProperty("preservePanY", fromPan);
        bool initial = requestedFwhm <= 0;
        if (!initial || !timings->overall.isValid())
            timings->overall.start();
        timings->preview.start();
        if (!initial)
            quantumStatus(Phase::Done,"Reusing saved transitions");
        graphStatus(Phase::Busy,"Preparing frequency range");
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
        QVector<double> refs;
        std::vector<double> radii;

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
            double sumJ = 0.0;
            for (unsigned j = 0; j < s.model.nspins; ++j) {
                if (i == j)
                    continue;
                const double absJ = std::abs(
                    s.model.J_hz[std::min(i,j)][std::max(i,j)]);
                sumJ += absJ;
            }
            radii.push_back(0.5*sumJ);
        }

        bool mixed = QFileInfo::exists(
            QDir(jobDir).filePath("isotope-mixture.json"));
        const auto groups = ssSuggestGroups(s.model);
        const int groupCount = process->property("groupCount").toInt();
        const bool grouped = groupCount > 0;
        if (grouped && (mixed || groups.empty() ||
            *std::max_element(groups.begin(), groups.end()) + 1 != groupCount)) {
            finishPreview("Inconsistent observer group metadata", false);
            return;
        }

        // Scan actual AC pairs once per job. Include every nonzero
        // transition, even a weak satellite or a cancelled total line.
        if (render->property("rangeJob").toString() != jobDir) {
            ssgroupwindow::Bands bands(
                std::vector<double>(refs.cbegin(),refs.cend()),radii);
            ssgroupwindow::Range fullRange;
            auto scan = [&bands,&fullRange,checkRenderCancel](const QString &path) -> bool {
                QFile f(path);
                if (!f.open(QIODevice::ReadOnly)) return false;
                QByteArray h = f.read(64);
                if (h.size()!=64 || h.left(8)!=QByteArray("SSSPBIN\0",8))
                    return false;
                auto u32=[](const char *p) {
                    return qFromLittleEndian<quint32>(reinterpret_cast<const uchar*>(p));
                };
                auto u64=[](const char *p) {
                    return qFromLittleEndian<quint64>(reinterpret_cast<const uchar*>(p));
                };
                auto real=[&](const char *p) {
                    quint64 bits=u64(p); double v;
                    std::memcpy(&v,&bits,8); return v;
                };
                quint32 n=u32(h.constData()+16);
                quint64 levels=u64(h.constData()+24), pairs=u64(h.constData()+32);
                if (u32(h.constData()+8)!=1 || u32(h.constData()+12)!=64 ||
                    u32(h.constData()+20)!=0 || n<1 || n>16 || !levels ||
                    levels>(quint64(1)<<n) || pairs>levels*(levels+1)/2 ||
                    quint64(f.size())!=64+16*(levels+pairs)) return false;
                QByteArray table=f.read(qint64(16*levels));
                if (quint64(table.size())!=16*levels) return false;
                QVector<double> e;
                for (quint64 i=0;i<levels;++i) {
                    double v=real(table.constData()+16*i);
                    if (!std::isfinite(v) || (!e.isEmpty() && v<=e.last()))
                        return false;
                    e.append(v);
                }
                while (pairs) {
                    if (checkRenderCancel()) return false;
                    quint64 count=std::min(pairs,quint64(4096));
                    QByteArray data=f.read(qint64(16*count));
                    if (quint64(data.size())!=16*count) return false;
                    for (quint64 i=0;i<count;++i) {
                        const char *p=data.constData()+16*i;
                        quint32 a=u32(p), b=u32(p+4);
                        double strength=real(p+8);
                        if (a>b || b>=levels || !std::isfinite(strength) ||
                            strength<0) return false;
                        if (a!=b && strength>0) {
                            double freq=e[b]-e[a];
                            if (!std::isfinite(freq)) return false;
                            fullRange.include(freq);
                            bands.add(freq,strength);
                        }
                    }
                    pairs-=count;
                }
                return true;
            };
            QDir job(jobDir);
            QString total=job.filePath("spectrum.ssp");
            bool ok=scan(total);
            for (int g=0; ok && g<groupCount; ++g)
                ok=scan(total+QString(".g%1.ssp").arg(g));
            if (ok && mixed && QFileInfo::exists(job.filePath("absent.ssp")))
                ok=scan(job.filePath("absent.ssp"));
            if (!ok) {
                finishPreview(render->property("cancelRequested").toBool() ?
                    "Rendering cancelled" : "Cannot determine actual SSP frequency range",false);
                return;
            }
            QVariantList ranges;
            for (unsigned i=0;i<s.model.nspins;++i) {
                const auto r=bands.range(i);
                ranges.append(QVariant::fromValue(QPointF(r.lo,r.hi)));
            }
            render->setProperty("groupRanges",ranges);
            render->setProperty("rangeJob",jobDir);
            if (!fullRange.valid()) {
                // An all-DC or zero-strength model has no AC line centers.
                // Show a finite empty positive-frequency window.
                fullRange={0.0,0.0};
                runLog->appendPlainText("No nonzero AC transitions");
            } else {
                runLog->appendPlainText(QString("Nonzero AC frequencies: %1 .. %2 Hz")
                    .arg(fullRange.lo,0,'g',12).arg(fullRange.hi,0,'g',12));
            }
            render->setProperty("rangeMinimum",fullRange.lo);
            render->setProperty("rangeMaximum",fullRange.hi);
        }

        // Full spectrum contains every nonzero AC transition in every
        // requested channel. Padding is display-only and independent of
        // the old SET window fields. Unlike a group fit, do not discard
        // weak remote lines from the bounds of the complete spectrum.
        const auto fullRange=ssgroupwindow::padded(
            {render->property("rangeMinimum").toDouble(),
             render->property("rangeMaximum").toDouble()},fwhm);
        if (!fullRange.valid() || fullRange.hi<=fullRange.lo) {
            finishPreview("Invalid full spectrum range",false);
            return;
        }

        const auto fullGrid=sspreview::choose(fullRange.lo,fullRange.hi,fwhm);
        const bool fullFits=fullGrid.quality==sspreview::Quality::Fine ||
                            fullGrid.quality==sspreview::Quality::Coarse;

        // A cancelled initial range scan may leave the preceding
        // job's menu intact. Populate it on the retry as well.
        if (initial || render->property("windowMenuJob").toString()!=jobDir)
        {
            QSignalBlocker blocker(windowMode);
            windowMode->clear();
            windowMode->addItem("Full spectrum", -1);
            const QVariantList ranges=render->property("groupRanges").toList();

            for (unsigned i = 0; i < s.model.nspins; ++i)
            {
                // One reference per group, using its first member.
                // These select frequency ranges, not observer components.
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
                    ranges.value(int(i)), Qt::UserRole+2);
                windowMode->setItemData(windowMode->count()-1,
                    QString("Spins: %1. Reference spin: %2. Frequency window.")
                        .arg(members.join(", ")).arg(i), Qt::ToolTipRole);
            }

            windowMode->addItem("Custom range", -2);
            windowMode->setCurrentIndex(0);
            refreshWindowControls();
            render->setProperty("windowMenuJob",jobDir);
        }

        // Full spectrum remains selectable, even at high fields.
        const int fullIndex = windowMode->findData(-1);
        if (auto *model = qobject_cast<QStandardItemModel *>(windowMode->model())) {
            if (auto *item = model->item(fullIndex)) {
                item->setEnabled(true);
                item->setText(fullFits ? "Full spectrum" : "Full spectrum (overview)");
            }
        }
        int mode = windowMode->currentData().toInt();
        bool local = mode != -1;
        double lo = fullRange.lo, hi = fullRange.hi;
        auto num = [](double value)
        { return QString::number(value, 'g', 17); };

        if (local)
        {
            if (mode < -2 || mode >= refs.size())
            {
                finishPreview("Invalid window selection", false);
                return;
            }
            double center = windowCenter->value();
            double half = windowHalf->value();
            lo = std::max(0.0, center-half);
            hi = center+half;
        }

        if (!std::isfinite(lo) || !std::isfinite(hi) || hi<=lo) {
            finishPreview("Invalid frequency range",false);
            return;
        }
        const auto grid=sspreview::choose(lo,hi,fwhm);
        if (grid.quality==sspreview::Quality::Invalid) {
            finishPreview("Frequency window below numerical precision",false);
            return;
        }
        const bool overview=grid.quality==sspreview::Quality::Overview;
        const double step=grid.step;
        if (grid.quality==sspreview::Quality::Coarse)
            runLog->appendPlainText(QString(
                "Fine grid exceeds the size limit; using the previous detail resolution. "
                "Single-line gridding error bound: <= %1%. "
                "A narrower window may improve resolution.")
                .arg(100.0*std::pow(step/fwhm,2),0,'g',6));
        const QString windowKey=(local ? QString("local:") : QString("full:"))+
            num(lo)+":"+num(hi)+(overview ? ":overview" : ":detail");
        render->setProperty("overview",overview);
        // The overview's integrated strengths and the detailed curve's
        // normalized heights are different quantities; reset Y when
        // switching between them.
        const bool sameRepresentation=
            render->property("displayedOverview").toBool()==overview;
        render->setProperty("preservePanY",fromPan && sameRepresentation);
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

        // Total is always black in group mode, independent of the window.
        if (grouped)
            color = QColor(35,35,35);
        render->setProperty("requestCurveColor", color.name());
        render->setProperty("requestCurveLabel",
            windowMode->currentText() +
                (overview ? QString(" | AC strength/bin") : QString()) +
                (mixed ? QString(" | Natural abundance") : QString()) +
                (grouped ? QString(" | Group components") : QString()));

        render->setProperty("requestWindowKey", windowKey);
        render->setProperty("requestJob",jobDir);
        render->setProperty("requestPlotKey",plotKey());
        render->setProperty("keepZoom", retain &&
            render->property("displayedWindowKey").toString() == windowKey);

        QDir bin(QCoreApplication::applicationDirPath());
        QString localReader = numericalTool("ssp_read_window.exe");

        QString mixer = bin.absoluteFilePath("SpinSpecIsotopeMix.exe");
        if (!QFileInfo(localReader).isFile() ||
            (mixed && !QFileInfo(mixer).isFile()))
        {
            finishPreview("Spectrum processing tools not found", false);
            return;
        }

        QStringList groupInputs, groupLabels, groupColors;
        if (grouped) {
            // Check that all files share precisely the same energy table
            // and header (except pair count). The reader will subsequently
            // validate each transition and the entire file.
            auto signature = [](const QString &path) -> QByteArray {
                QFile file(path);
                if (!file.open(QIODevice::ReadOnly))
                    return {};
                QByteArray h = file.read(64);
                if (h.size() != 64 || h.left(8) != QByteArray("SSSPBIN\0", 8))
                    return {};
                const auto *p = reinterpret_cast<const uchar *>(h.constData());
                quint32 version = qFromLittleEndian<quint32>(p+8);
                quint32 size = qFromLittleEndian<quint32>(p+12);
                quint32 n = qFromLittleEndian<quint32>(p+16);
                quint32 reserved = qFromLittleEndian<quint32>(p+20);
                quint64 levels = qFromLittleEndian<quint64>(p+24);
                quint64 pairs = qFromLittleEndian<quint64>(p+32);
                if (version != 1 || size != 64 || reserved != 0 ||
                    n < 1 || n > 16 || levels == 0 ||
                    levels > (quint64(1) << n) ||
                    pairs > levels*(levels+1)/2 ||
                    quint64(file.size()) != 64+16*(levels+pairs))
                    return {};
                QByteArray table = file.read(qint64(16*levels));
                if (table.size() != qint64(16*levels))
                    return {};
                h.remove(32, 8);
                return h + table;
            };

            const QDir job(jobDir);
            const QString total = job.absoluteFilePath("spectrum.ssp");
            const QByteArray reference = signature(total);
            if (reference.isEmpty()) {
                finishPreview("Invalid total SSP", false);
                return;
            }
            groupInputs.append(total);
            if (job.entryList({"spectrum.ssp.g*.ssp"}, QDir::Files).size()
                != groupCount) {
                finishPreview("Incomplete observer group file set", false);
                return;
            }

            QSet<QString> usedColors;
            const QStringList fallback = {
                "#148241", "#bb6a00", "#00818b", "#77513d",
                "#566477", "#1e5abe", "#c82323"
            };
            for (int g = 0; g < groupCount; ++g) {
                const QString inputPath = total + QString(".g%1.ssp").arg(g);
                if (signature(inputPath) != reference) {
                    finishPreview("Observer group SSP energy tables differ", false);
                    return;
                }
                groupInputs.append(inputPath);

                auto it = std::find(groups.begin(), groups.end(), g);
                if (it == groups.end()) {
                    finishPreview("Invalid observer group ID", false);
                    return;
                }
                int i = int(it-groups.begin());
                double gamma = s.model.gamma_mhz_t[i];
                int isotopeId = ssIsotopeIndex(gamma);
                QString isotope = isotopeId >= 0
                    ? QString::fromLatin1(ssIsotopePresets[isotopeId].name)
                    : QString("gamma=%1").arg(gamma,0,'g',6);
                groupLabels.append(QString("G%1 (%2, %3 ppm)")
                    .arg(g).arg(isotope).arg(s.model.shift_ppm[i],0,'g',7));

                QString chosen = isotopeId == SS_H1 ? "#1e5abe" :
                                 isotopeId == SS_P31 ? "#c82323" : "#148241";
                if (usedColors.contains(chosen))
                    for (const auto &candidate : fallback)
                        if (!usedColors.contains(candidate)) {
                            chosen = candidate;
                            break;
                        }
                usedColors.insert(chosen);
                groupColors.append(chosen);
            }
        }

        if (!initial)
            runLog->appendPlainText("\nUpdating spectrum; no diagonalization required");

        left->setEnabled(false);
        fileMenu->setEnabled(false);
        libraryMenu->setEnabled(false);
        settingsMenu->setEnabled(false);
        windowControls->setEnabled(false);
        componentBar->setEnabled(false);
        if (!retain)
            spectrum->setText("Preparing spectrum...");
        window.statusBar()->showMessage("Preparing spectrum...");
        window.calculation = render;

        render->setWorkingDirectory(previewDir);
        render->setProperty("stage",grouped ? 3 : 2);
        render->setProperty("fwhm", num(fwhm));
        logTime("Preview preparation (model, range, files)",timings->preview);

        if (grouped)
        {
            const QDir preview(previewDir);
            QStringList outputs{preview.absoluteFilePath("spectrum.csv")};
            for (int g = 0; g < groupCount; ++g)
                outputs.append(preview.absoluteFilePath(
                    QString("group-%1.csv").arg(g)));

            const QStringList common = {
                "--window", num(lo), num(hi), num(step), num(fwhm)
            };
            render->setProperty("groupInputs", groupInputs);
            render->setProperty("groupOutputs", outputs);
            render->setProperty("groupLabels", groupLabels);
            render->setProperty("groupColors", groupColors);
            render->setProperty("groupWindowArgs", common);
            render->setProperty("groupReader", localReader);
            runLog->appendPlainText(
                "Group preview: all components on one frequency grid");
            launchGroupChannel(0);
        }
        else if (mixed)
        {
            graphStatus(Phase::Busy,"Rendering isotope mixture");
            runLog->appendPlainText(
                "Natural abundance: rendering both cached components");
            QStringList args{"window",localReader,jobDir,
                num(lo),num(hi),num(step),num(fwhm),"spectrum.csv"};
            if (overview) args.append("--overview");
            launchRender(mixer,args);
        }
        else
        {
            graphStatus(Phase::Busy,overview ? "Rendering overview" :
                         "Rendering frequency window");
            runLog->appendPlainText(QString("Frequency window: %1 .. %2 Hz")
                                    .arg(num(lo)).arg(num(hi)));
            QStringList args{QDir(jobDir).filePath("spectrum.ssp"),
                "--window",num(lo),num(hi),num(step),num(fwhm),"spectrum.csv"};
            if (overview) args.append("--overview");
            launchRender(localReader,args);
        }
    };

    QObject::connect(
        process, &QProcess::finished, &window,
        [=, &window, &cachedJob, &cachedPhysicsKey](
            int code, QProcess::ExitStatus status)
        {
            appendOutput();
            const QString elapsed = QString::number(
                timings->engine.isValid() ? timings->engine.elapsed()/1000.0 : 0.0,
                'f',3);
            logTime("Engine process wall time (including startup)",timings->engine);
            timings->engine.invalidate();

            if (process->property("cancelRequested").toBool()) {
                cachedJob.clear();
                cachedPhysicsKey.clear();
                restoreUi();
                quantumStatus(Phase::Idle,"Calculation cancelled");
                graphStatus(Phase::Idle,"Not rendered");
                logTime("Total to cancellation",timings->overall);
                timings->overall.invalidate();
                spectrum->setText("Calculation cancelled");
                runLog->appendPlainText("Incomplete results retained in "+process->workingDirectory());
                window.statusBar()->showMessage("Calculation cancelled");
                return;
            }

            QString path = QDir(process->workingDirectory())
                .filePath("spectrum.ssp");

            QFile result(path);

            bool valid = result.open(QIODevice::ReadOnly)
                && result.read(8) == QByteArray("SSSPBIN\0", 8);

            if (status == QProcess::NormalExit &&
                code == 0 && valid)
            {
                cachedJob = process->workingDirectory();
                cachedPhysicsKey = process->property("physicsKey").toString();
                quantumStatus(Phase::Done,QString("Completed (%1 s)").arg(elapsed));
                startPreview(cachedJob, 0);
            }
            else
            {
                restoreUi();
                quantumStatus(Phase::Failed,"Calculation failed");
                graphStatus(Phase::Idle,"Not rendered");
                logTime("Total to calculation failure",timings->overall);
                timings->overall.invalidate();
                spectrum->setText("Calculation failed");
                window.statusBar()->showMessage(
                    "Calculation failed. See log.");
            }
        });

    QObject::connect(
        process, &QProcess::errorOccurred, &window,
        [=, &window](QProcess::ProcessError error)
        {
            if (error == QProcess::Crashed &&
                process->property("cancelRequested").toBool()) {
                runLog->appendPlainText("Calculation process stopped after cancellation request.");
                return;
            }
            runLog->appendPlainText(process->errorString());

            if (error == QProcess::FailedToStart)
            {
                restoreUi();
                quantumStatus(Phase::Failed,"Engine failed to start");
                graphStatus(Phase::Idle,"Not rendered");
                logTime("Engine failed to start",timings->engine);
                timings->engine.invalidate();
                timings->overall.invalidate();
                window.statusBar()->showMessage(
                    "Cannot start calculation");
                spectrum->setText("Cannot start calculation");
            }
        });

    QObject::connect(
        calculate, &QPushButton::clicked, &window,
        [=, &window, &cachedJob, &cachedPhysicsKey, &enginePending]()
        {
            if (window.busy || process->state() != QProcess::NotRunning ||
                render->state() != QProcess::NotRunning)
                return;
            autoPreviewTimer->stop();
            timings->overall.start();

            // Route the single action according to the actual model and
            // the last successful calculation, before allocating a job.
            invalidateSpectrum();
            const QString key = physicsKey();
            if (!key.isEmpty() && key == cachedPhysicsKey &&
                !cachedJob.isEmpty() &&
                QFileInfo(QDir(cachedJob).filePath("spectrum.ssp")).isFile()) {
                if (previewCurrent()) {
                    window.statusBar()->showMessage("Spectrum is up to date");
                    timings->overall.invalidate();
                } else
                    startPreview(cachedJob, width->value());
                return;
            }

            QString engine = numericalTool("spinspec.exe");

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

            const QString root = outputRoot();
            if (root.isEmpty() || !QDir::isAbsolutePath(root) ||
                !QFileInfo(root).isDir())
            {
                QMessageBox::warning(&window, "Output directory unavailable",
                    "Choose an existing calculation output directory in "
                    "Settings > Calculation output directory...\n\n"
                    "Current: " + (root.isEmpty() ? QString("Not configured") :
                                  QDir::toNativeSeparators(root)));
                return;
            }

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

            // Use the same saved model for the calculation, group
            // partition and preflight resource estimate.
            SSSet snapshot{};
            char error[2048] = {};
            const QByteArray encoded = QFile::encodeName(input);
            if (ss_set_read(encoded.constData(), &snapshot,
                            error, sizeof(error)) != 0) {
                QMessageBox::critical(&window,"Invalid model",
                                      QString::fromLocal8Bit(error));
                return;
            }

            int groupCount = 0;
            QStringList ids;
            bool reducedIsotope = false;
            if (natural) {
                int sites = 0;
                for (unsigned i=0; i<snapshot.model.nspins; ++i) {
                    int id = ssIsotopeIndex(snapshot.model.gamma_mhz_t[i]);
                    if (id < 0) {
                        QMessageBox::warning(&window,"Unsupported isotope",
                            "Use fully enriched mode for custom gamma.");
                        return;
                    }
                    if (id == SS_C13 || id == SS_SI29)
                        ++sites;
                }
                if (sites > 1) {
                    QMessageBox::warning(&window,"Isotope composition",
                        "Natural abundance currently supports only one variable C/Si site.");
                    return;
                }
                reducedIsotope = sites == 1;
            }
            if (!natural && groupResolved->isChecked()) {
                const auto groups = ssSuggestGroups(snapshot.model);
                if (groups.empty()) {
                    QMessageBox::critical(&window, "Invalid model",
                                          "Empty observer group partition.");
                    return;
                }
                groupCount = *std::max_element(groups.begin(), groups.end()) + 1;
                for (int id : groups)
                    ids.append(QString::number(id));
            }

            const auto estimate = ssestimate::estimate(
                snapshot.model.nspins,unsigned(groupCount),reducedIsotope);
            const auto gib = [](std::uint64_t bytes) {
                return QString::number(double(bytes)/ssestimate::GiB,'f',2);
            };
            const auto duration = [](double seconds) -> QString {
                if (seconds < 1.0)
                    return "< 1 s";
                if (seconds < 60.0)
                    return QString("~%1 s").arg(std::ceil(seconds),0,'f',0);
                if (seconds < 3600.0)
                    return QString("~%1 min").arg(seconds/60.0,0,'f',1);
                return QString("~%1 h").arg(seconds/3600.0,0,'f',1);
            };
            QStorageInfo storage(job.path());
            storage.refresh();
            const qint64 freeDisk = storage.bytesAvailable();
            if (!storage.isValid() || !storage.isReady() ||
                storage.isReadOnly() || freeDisk < 0 ||
                std::uint64_t(freeDisk) < estimate.diskTarget) {
                QMessageBox::warning(&window,"Insufficient disk space",
                    QString("Conservative free-space requirement: %1 GiB.\n"
                            "Available: %2.\n"
                            "Choose a larger writable output volume in Settings.")
                        .arg(gib(estimate.diskTarget))
                        .arg(freeDisk < 0 ? QString("unknown") :
                             gib(std::uint64_t(freeDisk))+" GiB"));
                return;
            }

            QString ramAvailable = "Unknown";
            QString commitAvailable = "Unknown";
            bool pagingWarningAccepted = false;
#ifdef Q_OS_WIN
            MEMORYSTATUSEX memory{};
            memory.dwLength = sizeof(memory);
            if (GlobalMemoryStatusEx(&memory)) {
                const auto physical = std::uint64_t(memory.ullAvailPhys);
                const auto commit = std::uint64_t(memory.ullAvailPageFile);
                ramAvailable = gib(physical)+" GiB";
                commitAvailable = gib(commit)+" GiB";
                const auto decision=ssestimate::memoryDecision(
                    physical,commit,estimate.availableRamTarget);
                if (decision==ssestimate::MemoryDecision::BlockCommit) {
                    QMessageBox::warning(&window,"Insufficient available commit",
                        QString("Conservative available-memory budget: %1 GiB.\n"
                                "Available physical RAM: %2 GiB.\n"
                                "Available commit: %3 GiB.\n"
                                "Close other applications or reduce the spin count.")
                            .arg(gib(estimate.availableRamTarget))
                            .arg(gib(physical)).arg(gib(commit)));
                    timings->overall.invalidate();
                    return;
                }
                if (decision==ssestimate::MemoryDecision::WarnPhysical) {
                    const auto answer=QMessageBox::question(&window,"Low physical RAM",
                        QString("Recommended available RAM: %1 GiB.\n"
                                "Available physical RAM: %2 GiB.\n"
                                "Available commit: %3 GiB.\n\n"
                                "The conservative commit budget is met, but Windows may "
                                "use the page file. This can substantially slow the calculation "
                                "and the computer. Closing other applications is recommended. "
                                "Allocation is not guaranteed.\n\n"
                                "Continue anyway?")
                            .arg(gib(estimate.availableRamTarget))
                            .arg(gib(physical)).arg(gib(commit)),
                        QMessageBox::Yes | QMessageBox::No,QMessageBox::No);
                    if (answer!=QMessageBox::Yes) {
                        timings->overall.invalidate();
                        return;
                    }
                    pagingWarningAccepted=true;
                }
            }
#endif
            const QString estimateText = QString(
                "Spins: %1 | Hilbert dimension: %2 | Largest block: %3\n"
                "Observer passes: %4 | Isotopologues: %5\n"
                "Candidate transitions per primary pass: %6\n"
                "Indicative engine time: %7\n"
                "Estimated engine peak allocation: %8 GiB\n"
                "Recommended available RAM: %9 GiB (available: %10)\n"
                "Available commit: %11\n"
                "Conservative disk budget: %12 GiB (available: %13 GiB)")
                .arg(snapshot.model.nspins)
                .arg(qulonglong(estimate.primary.dimension))
                .arg(qulonglong(estimate.primary.largestBlock))
                .arg(estimate.observerPasses)
                .arg(estimate.isotopologues)
                .arg(qulonglong(estimate.primary.candidates))
                .arg(duration(estimate.seconds))
                .arg(gib(estimate.primary.engineBytes))
                .arg(gib(estimate.availableRamTarget))
                .arg(ramAvailable)
                .arg(commitAvailable)
                .arg(gib(estimate.diskTarget))
                .arg(gib(std::uint64_t(freeDisk)));

            if (snapshot.model.nspins >= 13 || estimate.seconds >= 10.0) {
                const auto answer = QMessageBox::question(&window,
                    "Large spin-system calculation",
                    estimateText +
                    "\n\nApproximate engine time calibrated to previous four-thread "
                    "development-PC runs; actual time may differ substantially. "
                    "Spectrum rendering is additional. Use Cancel to stop the operation.\n\n"
                    "Start calculation?",
                    QMessageBox::Yes | QMessageBox::No,QMessageBox::No);
                if (answer != QMessageBox::Yes) {
                    timings->overall.invalidate();
                    return;
                }
            }

            cachedJob.clear();
            cachedPhysicsKey.clear();
            updateCalculateLabel();
            componentBar->hide();
            saveImage->setEnabled(false);

            job.setAutoRemove(false);

            process->setWorkingDirectory(job.path());
            process->setProperty("physicsKey",key);
            process->setProperty("groupCount", groupCount);
            if (natural)
            {
                process->setProgram(mixer);
                process->setArguments({"calculate", engine});
            }
            else
            {
                process->setProgram(engine);
                QStringList args{"model.set", "spectrum.ssp", "--binary"};
                if (groupCount > 0) {
                    args.append("--groups");
                    args.append(ids.join(","));
                }
                process->setArguments(args);
            }

            auto env = QProcessEnvironment::systemEnvironment();
            env.insert("OPENBLAS_NUM_THREADS", "4");
            env.insert("OMP_NUM_THREADS", "4");
            // The preflight budget assumes the production 64 MiB
            // run buffer, not the test-only environment override.
            env.remove("SPINSPEC_RUN_RECORDS");
            process->setProcessEnvironment(env);

            enginePending.clear();
            process->setProperty("progressIsotopologue",QString());
            runLog->clear();
            runLog->appendPlainText("Output: " + job.path());
            runLog->appendPlainText(estimateText);
            if (pagingWarningAccepted)
                runLog->appendPlainText("Low physical RAM warning accepted; paging may slow calculation.");
            runLog->appendPlainText("Time estimate is heuristic; rendering is additional.");
            if (groupCount > 0)
                runLog->appendPlainText("Observer groups: " + ids.join(", "));

            quantumStatus(Phase::Busy,"Starting engine");
            graphStatus(Phase::Idle,"Waiting for transitions");
            spectrum->setText("Calculating spectrum...");
            window.statusBar()->showMessage("Calculating...");

            left->setEnabled(false);
            fileMenu->setEnabled(false);
        libraryMenu->setEnabled(false);
            settingsMenu->setEnabled(false);
            windowControls->setEnabled(false);
            componentBar->setEnabled(false);

            // Do not count time spent considering the confirmation
            // dialog as quantum computation time.
            if (pagingWarningAccepted || snapshot.model.nspins >= 13 || estimate.seconds >= 10.0)
                timings->overall.restart();
            logTime("Job preparation before engine start",timings->overall);
            process->setProperty("cancelRequested",false);
            window.busy=true;
            window.calculation=process;
            cancelButton->setText("Cancel calculation");
            cancelButton->setEnabled(true);
            timings->engine.start();
            process->start();
        });

    width->setKeyboardTracking(false);

    auto canPreview = [=, &cachedJob, &cachedPhysicsKey,&window]()
    {
        return !window.busy && !cachedJob.isEmpty()
            && physicsKey() == cachedPhysicsKey
            && left->isEnabled()
            && windowControls->isEnabled()
            && process->state() == QProcess::NotRunning
            && render->state() == QProcess::NotRunning
            && QApplication::activeModalWidget() == nullptr;
    };

    spectrum->setWindowPanHandler([=, &cachedJob](double lo, double hi)
    {
        if (!canPreview())
            return;
        const int custom = windowMode->findData(-2);
        const double half = (hi-lo)/2.0;
        const double center = lo+half;
        if (custom < 0 || !std::isfinite(center) ||
            half < windowHalf->minimum() || half > windowHalf->maximum() ||
            center > windowCenter->maximum())
            return;
        autoPreviewTimer->stop();
        {
            QSignalBlocker a(windowMode), b(windowCenter), c(windowHalf);
            windowMode->setCurrentIndex(custom);
            refreshWindowControls();
            windowCenter->setValue(center);
            windowHalf->setValue(half);
        }
        startPreview(cachedJob, width->value(),
                     !render->property("overview").toBool());
    });

    auto requestPreview = [=]()
    {
        if (canPreview())
            autoPreviewTimer->start();
    };

    QObject::connect(
        autoPreviewTimer, &QTimer::timeout,
        &window, [=, &cachedJob]()
        {
            if (canPreview() && !previewCurrent())
                startPreview(cachedJob, width->value());
        });

    QObject::connect(
        windowMode, &QComboBox::activated,
        &window, [=](int)
        {
            const int mode=windowMode->currentData().toInt();
            if (mode>=0)
                fitGroupWindow();
            if (mode!=-2 && spectrum->hasSpectrum())
                spectrum->resetZoom();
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

    QObject::connect(calculate, &QPushButton::pressed,
                     autoPreviewTimer, &QTimer::stop);

    window.statusBar()->showMessage("Ready");
    window.show();

    return app.exec();
}

