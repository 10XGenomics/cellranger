//! cr_websummary
#![deny(missing_docs)]

extern crate self as cr_websummary;

use self::alert::Alert;
use anyhow::Result;
use metric::{PercentMetric, TxHashMap};
use plotly::Layout;
use plotly::common::Anchor;
use plotly::layout::{Axis, AxisType, HoverMode, Legend};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use serde_json::value::RawValue;
use std::default::Default;
use std::fmt::{Display, Formatter};
use std::str::FromStr;
use thousands::Separable;

mod alert;
mod multi;
mod value;

pub use self::alert::{AlertContext, AlertLevel, AlertSpec};
pub use self::multi::{antigen, metrics, plots, websummary, websummary_vdj};

/// Web summary command type.
#[derive(Debug, Serialize, Deserialize, Clone)]
pub enum WsCommand {
    /// Cell Ranger command.
    #[serde(rename = "Cell Ranger")]
    Cellranger,
    /// Space Ranger command.
    #[serde(rename = "Space Ranger")]
    Spaceranger,
}

impl Display for WsCommand {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            WsCommand::Cellranger => write!(f, "Cell Ranger"),
            WsCommand::Spaceranger => write!(f, "Space Ranger"),
        }
    }
}

/// Web summary subcommand type.
#[derive(Debug, Serialize, Deserialize, Clone)]
#[serde(rename_all = "lowercase")]
pub enum WsSubCommand {
    /// Count subcommand.
    Count,
    /// Aggr subcommand.
    Aggr,
    /// Multi subcommand.
    Multi,
}

impl Display for WsSubCommand {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            WsSubCommand::Count => write!(f, "count"),
            WsSubCommand::Aggr => write!(f, "aggr"),
            WsSubCommand::Multi => write!(f, "multi"),
        }
    }
}

/// Web summary sample information.
#[derive(Debug, Serialize, Deserialize, Clone)]
pub struct WsSample {
    /// The subcommand.
    pub subcommand: WsSubCommand,
    /// The command.
    pub command: WsCommand,
    /// The sample ID.
    pub id: String,
    /// The sample description.
    pub description: String,
}

impl WsSample {
    /// Create a new aggr sample.
    pub fn aggr(id: String, description: String) -> Self {
        WsSample {
            subcommand: WsSubCommand::Aggr,
            command: WsCommand::Cellranger,
            id,
            description,
        }
    }

    /// Create a new multi sample.
    pub fn multi(id: String, description: String) -> Self {
        WsSample {
            subcommand: WsSubCommand::Multi,
            command: WsCommand::Cellranger,
            id,
            description,
        }
    }
}

/// A tab in the web summary.
#[derive(Debug, Clone, Serialize)]
pub struct Tab<C: Alert> {
    /// The tab content.
    pub content: C,
    alerts: Vec<AlertSpec>,
}

impl<C: Alert> Tab<C> {
    /// Create a new tab with the given content and context.
    pub fn new(content: C, context: &AlertContext) -> Self {
        let mut alerts = content.alerts(context);
        // All tabs should have an alert if preflight was skipped.
        if context.no_preflight {
            alerts.push(AlertSpec {
                level: AlertLevel::Warn,
                title: "Analysis preflight checks were skipped".to_string(),
                formatted_value: String::default(),
                message: "Your analysis was run without preflight checks and may have used non-standard settings. Please carefully review your results.".to_string(),
            });
        }
        Tab { content, alerts }
    }
}

/// Threshold status.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Threshold {
    /// Threshold passed.
    Pass,
}

/// A percent value.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
#[serde(untagged)]
pub enum Percent {
    /// Percent metric.
    Metric(PercentMetric),
    /// Float value.
    Float(f64),
}

impl Default for Percent {
    fn default() -> Percent {
        Percent::Metric(PercentMetric::default())
    }
}

impl FromStr for Percent {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Percent> {
        let f = s.parse::<f64>()?;
        Ok(Percent::Float(f))
    }
}

impl From<PercentMetric> for Percent {
    fn from(src: PercentMetric) -> Self {
        Percent::Metric(src)
    }
}

impl From<Percent> for f64 {
    fn from(metric: Percent) -> f64 {
        match metric {
            Percent::Metric(metric) => metric.fraction().unwrap_or(f64::NAN),
            Percent::Float(f) => f,
        }
    }
}

/// A formatted metric for display.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct PrettyMetric(Box<str>);

impl Display for PrettyMetric {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl From<String> for PrettyMetric {
    fn from(value: String) -> Self {
        PrettyMetric(Box::from(value))
    }
}

impl PartialEq<str> for PrettyMetric {
    fn eq(&self, other: &str) -> bool {
        self.0.as_ref() == other
    }
}

impl PrettyMetric {
    /// Convert this `PrettyMetric` into a `String`.
    pub fn into_string(self) -> String {
        self.0.into_string()
    }

    /// Format an integer with comma separators.
    pub fn integer(src: i64) -> Self {
        PrettyMetric::from(src.separate_with_commas())
    }

    /// Format a fraction as a percentage.
    pub fn percent(m: f64) -> Self {
        PrettyMetric::from(format!("{:.1}%", 100.0 * m))
    }

    /// Format a count with percentage in parentheses.
    pub fn count_and_percent(m: PercentMetric) -> Self {
        PrettyMetric::from(if let Some(f) = m.fraction() {
            format!(
                "{} ({})",
                m.numerator.count().separate_with_commas(),
                PrettyMetric::percent(f)
            )
        } else {
            format!("{} (---%)", m.numerator.count())
        })
    }

    /// Format a decimal with comma separators.
    pub fn decimal(m: f64) -> Self {
        let without_comma = format!("{m:.2}");
        let parts: Vec<_> = without_comma.split('.').collect();
        PrettyMetric::from(format!(
            "{}.{}",
            PrettyMetric::integer(parts[0].parse::<i64>().unwrap()),
            parts[1]
        ))
    }
}

/// A hero metric displayed prominently.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct HeroMetric {
    /// The threshold status.
    pub threshold: Threshold,
    /// The metric name.
    pub name: String,
    /// The formatted metric value.
    pub metric: PrettyMetric,
}

/// Usually used to attach heading to a card with a help snippet
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct TitleWithHelp {
    /// The help text.
    #[serde(rename = "helpText")]
    pub help: String,
    /// The title.
    pub title: String,
}

/// Description of a specific term or metric under the collapsible help.
/// First element of the tuple is the term and the second element is the description.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct TermDesc(pub String, pub Vec<String>);
impl TermDesc {
    /// Create a term description with a single description.
    pub fn with_one_desc(term: impl ToString, desc: impl ToString) -> Self {
        TermDesc(term.to_string(), vec![desc.to_string()])
    }
}

/// A title with term descriptions.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct TitleWithTermDesc {
    /// The title.
    pub title: String,
    /// The term descriptions.
    pub data: Vec<TermDesc>,
}

/// A row in a table.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct TableRow(pub Vec<String>);

impl TableRow {
    /// Create a two-column row.
    pub fn two_col(c1: impl ToString, c2: impl ToString) -> Self {
        TableRow(vec![c1.to_string(), c2.to_string()])
    }
}

impl From<Vec<String>> for TableRow {
    fn from(item: Vec<String>) -> Self {
        TableRow(item)
    }
}

/// A grouping header for a table.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GroupingHeader {
    header: String,
    optional: bool,
}

/// A generic table with optional header and grouping.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct GenericTable {
    /// The header row.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub header: Option<Vec<String>>,
    /// The data rows.
    pub rows: Vec<TableRow>,
    /// The grouping header.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub grouping_header: Option<GroupingHeader>,
}

/// A named table.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct NamedTable {
    /// The table name.
    pub name: String,
    /// The table data.
    pub table: GenericTable,
}

/// A card with a table and help.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct CardWithTable {
    /// The table.
    pub table: GenericTable,
    /// The help text.
    pub help: TitleWithHelp,
}

impl Alert for CardWithTable {}

const DEFAULT_PLOTLY_CONFIG: &str = r#"{
    "displayModeBar": true,
    "staticPlot": false,
    "dragmode": "zoom",
    "modeBarButtons": [
        [
            "toImage"
        ]
    ]
}"#;

/// Return the default Plotly config.
pub fn default_plotly_config() -> Value {
    serde_json::from_str::<Value>(DEFAULT_PLOTLY_CONFIG).unwrap()
}

/// A chart with help text.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ChartWithHelp {
    /// The Plotly chart.
    pub plot: PlotlyChart,
    /// The help text.
    pub help: TitleWithHelp,
}

impl Alert for ChartWithHelp {}

/// A titled plot where the plot can have any data structure.
/// This is useful for e.g. the JIBES biplot.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct RawChartWithHelp {
    /// The raw plot data.
    pub plot: Box<RawValue>,
    /// The help text.
    pub help: TitleWithHelp,
}

impl Alert for RawChartWithHelp {}

/// A Plotly chart.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Default)]
pub struct PlotlyChart {
    /// The Plotly config.
    pub config: Value,
    /// The chart data.
    pub data: Vec<Value>,
    /// The chart layout.
    pub layout: Value,
}

impl PlotlyChart {
    /// Create a chart with the given layout and data.
    pub fn with_layout_and_data<D: Serialize>(layout: Layout, data: Vec<D>) -> Self {
        PlotlyChart {
            config: default_plotly_config(),
            data: data
                .into_iter()
                .map(|d| serde_json::to_value(&d).unwrap())
                .collect(),
            layout: serde_json::to_value(&layout).unwrap(),
        }
    }

    /// Create a new line plot.
    pub fn new_line_plot(
        x_data: Vec<f64>,
        y_data: Vec<f64>,
        x_label: String,
        y_label: String,
    ) -> Self {
        let data = TxHashMap::from_iter([("x".to_string(), x_data), ("y".to_string(), y_data)]);
        let layout = Layout::new()
            .show_legend(true)
            .margin(plotly::layout::Margin::new().right(40).left(60).top(0))
            .hover_mode(HoverMode::Closest)
            .x_axis(Axis::new().type_(AxisType::Category).title(x_label))
            .y_axis(Axis::new().title(y_label))
            .legend(
                Legend::new()
                    .y_anchor(Anchor::Top)
                    .y(0.99)
                    .x_anchor(Anchor::Left)
                    .x(0.01)
                    .background_color("#ffffff"),
            );

        Self::with_layout_and_data(layout, vec![data])
    }
}

/// A count and percent metric.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Default)]
pub struct CountAndPercent(pub PercentMetric);

/// Trait for making values pretty for display.
pub trait MakePretty {
    /// Format the value for display.
    fn make_pretty(&self) -> String;
    /// Format the value for CSV output.
    fn to_string_for_csv(&self) -> String;
    /// Convert to f64.
    fn as_f64(&self) -> f64;
}

impl MakePretty for Vec<String> {
    fn make_pretty(&self) -> String {
        self.join("<br>")
    }

    fn to_string_for_csv(&self) -> String {
        self.join(" ")
    }

    fn as_f64(&self) -> f64 {
        unreachable!("Vec<String> cannot be cast into f64")
    }
}

impl MakePretty for String {
    fn make_pretty(&self) -> String {
        self.clone()
    }

    fn to_string_for_csv(&self) -> String {
        self.clone()
    }

    fn as_f64(&self) -> f64 {
        unreachable!("String cannot be cast into f64")
    }
}

impl MakePretty for usize {
    fn make_pretty(&self) -> String {
        PrettyMetric::integer(*self as i64).into_string()
    }

    fn to_string_for_csv(&self) -> String {
        self.to_string()
    }

    fn as_f64(&self) -> f64 {
        *self as f64
    }
}

impl MakePretty for Percent {
    fn make_pretty(&self) -> String {
        match &self {
            Percent::Metric(m) => match m.fraction() {
                Some(f) => PrettyMetric::percent(f).into_string(),
                None => "---%".to_string(),
            },
            Percent::Float(f) => PrettyMetric::percent(*f).into_string(),
        }
    }

    fn to_string_for_csv(&self) -> String {
        self.as_f64().to_string()
    }

    fn as_f64(&self) -> f64 {
        match *self {
            Percent::Metric(m) => m.fraction().unwrap_or(f64::NAN),
            Percent::Float(f) => f,
        }
    }
}

impl MakePretty for CountAndPercent {
    fn make_pretty(&self) -> String {
        PrettyMetric::count_and_percent(self.0).into_string()
    }

    fn to_string_for_csv(&self) -> String {
        self.0.numerator.count().to_string()
    }

    fn as_f64(&self) -> f64 {
        self.0.numerator.count() as f64
    }
}

impl MakePretty for f64 {
    fn make_pretty(&self) -> String {
        PrettyMetric::decimal(*self).into_string()
    }

    fn to_string_for_csv(&self) -> String {
        self.to_string()
    }

    fn as_f64(&self) -> f64 {
        *self
    }
}

/// A float value that formats as an integer.
#[derive(Default, Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct FloatAsInt(pub f64);

impl MakePretty for FloatAsInt {
    fn make_pretty(&self) -> String {
        (self.0.round() as usize).make_pretty()
    }

    fn to_string_for_csv(&self) -> String {
        (self.0.round() as usize).to_string()
    }

    fn as_f64(&self) -> f64 {
        self.0
    }
}

/// The macro below allows us to declare a new card with a web summary table inside
/// in terms of a Table struct and a Row struct
/// The table serializes to JSON in the correct format for the web summary.
/// The Row can be converted into a generic TableRow (holding strings)
/// The table struct is defined as a vector of Rows. Conversion into generic CardWithTable is implemented
/// After conversion, the generic table type can be serialized to JSON
/// The MakePretty trait is how each Row element knows how to convert itself into a neatly formatted String
///
/// Example invocation:
///
///card_with_table!(
///    table_name: VdjAggrClonotypeTable,
///    row_name: VdjAggrClonotypeRow,
///    title: "Top 10 Clonotype CDR3 Sequences",
///    help_text: "TODO",
///    columns: {
///        id: usize : "Clonotype ID",
///        cdr3_aas : Vec<String> : "CDR3s",
///        num_cells: usize : "Frequency",
///        proportion: f64 : "Proportion"
///    }
///);
///
/// The implementation of the macro is sort of gnarly and that's because of the variable number of
/// columns and the fact that Rust macros can't return "partial" syntax elements (e.g. part of a struct).
/// Therefore things like the Row struct definition, the header formatting, and the Row printing
/// must be done with a "muncher" pattern where the desired things are built up recursively in the
/// macro inputs and then turned into the desired struct or vec all at once.
#[macro_export]
macro_rules! card_with_table {
    (
        table_name: $table_name:ident,
        row_name: $row_name:ident,
        title: $card_title:literal,
        help_text: $help_text:literal,
        columns: {
            $($col_id:ident : $col_ty:ty : $col_header:literal,)*
        }
    ) => {
        #[expect(missing_docs)]
        #[derive(Debug, Clone, Serialize, PartialEq)]
        #[serde(into = "CardWithTable")]
        pub struct $table_name(pub Vec<$row_name>);

        impl From<$table_name> for CardWithTable {
            fn from(src: $table_name) -> CardWithTable {
                let table = GenericTable {
                    header: Some(vec![$($col_header.to_string(),)*]),
                    rows: src.0.into_iter().map(|row| row.into()).collect(),
                    grouping_header: None,
                };
                let help = TitleWithHelp {
                    title: $card_title.to_string(),
                    help: $help_text.to_string(),
                };

                CardWithTable { table, help }
            }
        }

        /// One row within `$table_name`
        #[derive(Debug, Clone, Serialize, PartialEq, Default)]
        #[serde(into = "TableRow")]
        pub struct $row_name {
            $(
                /// A column
                pub $col_id: $col_ty,
            )*
        }

        impl From<$row_name> for TableRow {
            fn from(src: $row_name) -> TableRow {
                TableRow(vec![$(src.$col_id.make_pretty(),)*])
            }
        }
    };
    (
        table_name: $table_name:ident,
        row_name: $row_name:ident,
        title: $card_title:literal,
        help_text: $help_text:literal,
        columns: {
            $($col_id:ident : $col_ty:ty : $col_header:literal),*
        }
    ) => {
        card_with_table!(
            table_name: $table_name,
            row_name: $row_name,
            title: $card_title,
            help_text: $help_text,
            columns: {
                $($col_id : $col_ty : $col_header,)*
            }
        );
    };
}

#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    // this ensures insta knows where to find its snap tests
    let cwd = std::env::current_dir().unwrap();
    let workspace_root = cwd.parent().unwrap();
    unsafe { std::env::set_var("INSTA_WORKSPACE_ROOT", workspace_root) }
}
