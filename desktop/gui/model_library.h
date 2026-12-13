#pragma once

#include <QtWidgets>
#include <QFile>
#include <QDir>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QMap>
#include <QRegularExpression>

// Library files are ordinary SET models. Built-ins are Qt resources;
// the personal directory is separate from calculation output.
inline QString ssChooseLibraryModel(QWidget *parent, const QString &personalRoot)
{
    QDialog dialog(parent);
    dialog.setWindowTitle("SpinSpec model library");
    dialog.resize(720,500);
    auto *layout = new QVBoxLayout(&dialog);
    auto *search = new QLineEdit(&dialog);
    search->setPlaceholderText("Search model, category or filename...");
    search->setClearButtonEnabled(true);
    layout->addWidget(search);

    auto *tree = new QTreeWidget(&dialog);
    tree->setColumnCount(2);
    tree->setHeaderLabels({"Spin system","Model status"});
    tree->header()->setSectionResizeMode(0,QHeaderView::Stretch);
    tree->header()->setSectionResizeMode(1,QHeaderView::ResizeToContents);
    tree->setUniformRowHeights(true);
    layout->addWidget(tree,1);

    QMap<QString,QTreeWidgetItem*> categories;
    auto category = [&](const QString &name) {
        auto *item = categories.value(name,nullptr);
        if (!item) {
            item = new QTreeWidgetItem(tree,QStringList{name});
            item->setFlags(item->flags() & ~Qt::ItemIsSelectable);
            categories.insert(name,item);
        }
        return item;
    };
    auto add = [&](const QString &section, const QString &label,
                   const QString &status, const QString &path) {
        auto *item = new QTreeWidgetItem(category(section),QStringList{label,status});
        item->setData(0,Qt::UserRole,path);
        item->setToolTip(0,path);
        return item;
    };

    QFile catalog(":/models/catalog.json");
    int count = 0;
    if (catalog.open(QIODevice::ReadOnly)) {
        const auto doc = QJsonDocument::fromJson(catalog.readAll());
        for (const auto &value : doc.array()) {
            const auto entry = value.toObject();
            const QString path = ":/models/" + entry.value("path").toString();
            const QString section = entry.value("category").toString();
            const QString label = entry.value("label").toString();
            if (section.isEmpty() || label.isEmpty() || !QFile::exists(path))
                continue;
            QString status = entry.value("status").toString();
            if (status == "reference")
                status = "Existing example";
            add(section,label,status,path);
            ++count;
        }
    }

    auto *personal = category("My models");
    const QDir directory(personalRoot);
    const auto files = directory.entryInfoList(
        {"*.set"},QDir::Files|QDir::Readable,QDir::Name|QDir::IgnoreCase);
    for (const auto &file : files)
        add("My models",file.completeBaseName(),"Personal",file.absoluteFilePath());
    if (files.isEmpty()) {
        auto *empty = new QTreeWidgetItem(personal,QStringList{
            directory.exists() ? "No saved models yet" : "Library directory not created"});
        empty->setFlags(empty->flags() & ~Qt::ItemIsSelectable);
    }
    personal->setToolTip(0,QDir::toNativeSeparators(personalRoot));

    auto *note = new QLabel(
        QString("%1 built-in models. Illustrative/reduced models may omit couplings; "
                "existing examples are not a guarantee of literature validation. "
                "Opening a model does not start a calculation.\nPersonal folder: %2")
            .arg(count).arg(QDir::toNativeSeparators(personalRoot)),&dialog);
    note->setWordWrap(true);
    note->setTextInteractionFlags(Qt::TextSelectableByMouse);
    layout->addWidget(note);

    auto *buttons = new QDialogButtonBox(
        QDialogButtonBox::Open|QDialogButtonBox::Cancel,&dialog);
    auto *open = buttons->button(QDialogButtonBox::Open);
    open->setEnabled(false);
    layout->addWidget(buttons);
    auto selected = [=]() -> QString {
        auto *item = tree->currentItem();
        return item && !item->isHidden() &&
               (!item->parent() || !item->parent()->isHidden())
            ? item->data(0,Qt::UserRole).toString() : QString();
    };
    QObject::connect(tree,&QTreeWidget::currentItemChanged,&dialog,
        [=](QTreeWidgetItem*,QTreeWidgetItem*) {
            open->setEnabled(!selected().isEmpty());
        });
    QObject::connect(buttons,&QDialogButtonBox::accepted,&dialog,[&dialog,selected]() {
        if (!selected().isEmpty())
            dialog.accept();
    });
    QObject::connect(buttons,&QDialogButtonBox::rejected,&dialog,&QDialog::reject);
    QObject::connect(tree,&QTreeWidget::itemDoubleClicked,&dialog,
        [&dialog,selected](QTreeWidgetItem*,int) {
            if (!selected().isEmpty())
                dialog.accept();
        });
    QObject::connect(search,&QLineEdit::textChanged,&dialog,[=](const QString &text) {
        const QString term = text.trimmed();
        for (int i=0; i<tree->topLevelItemCount(); ++i) {
            auto *section = tree->topLevelItem(i);
            bool visible = false;
            for (int j=0; j<section->childCount(); ++j) {
                auto *item = section->child(j);
                const QString haystack = section->text(0)+" "+item->text(0)+" "+
                    item->text(1)+" "+item->data(0,Qt::UserRole).toString();
                const bool match = haystack.contains(term,Qt::CaseInsensitive);
                item->setHidden(!match);
                visible |= match;
            }
            section->setHidden(!visible);
            if (!term.isEmpty() && visible)
                section->setExpanded(true);
        }
        open->setEnabled(!selected().isEmpty());
    });
    tree->expandAll();
    search->setFocus();
    if (dialog.exec() != QDialog::Accepted)
        return {};
    return selected();
}

// A personal-library name is a filename, not a path. Check Windows
// restrictions on all platforms for portable SET files.
inline bool ssValidModelName(const QString &name)
{
    if (name.isEmpty() || name == "." || name == ".." ||
        name.endsWith('.') || name.endsWith(' ') ||
        name.toUtf8().size() > 200)
        return false;
    for (QChar c : name)
        if (c.unicode() < 32 || QString("/\\:*?\"<>|").contains(c))
            return false;
    const QString stem = name.section('.',0,0).trimmed().toUpper();
    static const QRegularExpression reserved(
        "^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])$");
    return !reserved.match(stem).hasMatch();
}
