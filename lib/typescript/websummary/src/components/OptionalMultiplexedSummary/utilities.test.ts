import { describe, expect, test } from "@jest/globals";

import { mergeIgnoreNull, mergeTabs } from "./utilities";

const alert = (title: string) => ({
  formatted_value: "",
  level: "INFO",
  message: title,
  title,
});

describe("mergeIgnoreNull", () => {
  test("keeps the first object's value where the second is null", () => {
    const a: Record<string, number | null> = { a: 1, b: 2 };
    const b: Record<string, number | null> = { a: null, b: 3 };

    expect(mergeIgnoreNull(a, b)).toEqual({ a: 1, b: 3 });
  });
});

describe("mergeTabs", () => {
  test("concatenates alerts, library first, instead of merging by index", () => {
    const sampleTab = { alerts: [alert("sample")], content: {} };
    const libraryTab = { alerts: [alert("library")], content: {} };

    const merged = mergeTabs(sampleTab, libraryTab);

    expect(merged.alerts.map((a) => a.title)).toEqual(["library", "sample"]);
  });

  test("shows an alert present on both tabs once", () => {
    const sampleTab = { alerts: [alert("shared")], content: {} };
    const libraryTab = { alerts: [alert("shared")], content: {} };

    const merged = mergeTabs(sampleTab, libraryTab);

    expect(merged.alerts.map((a) => a.title)).toEqual(["shared"]);
  });

  test("keeps alerts that exist on only one tab, library first", () => {
    const sampleTab = {
      alerts: [alert("shared"), alert("sample only")],
      content: {},
    };
    const libraryTab = {
      alerts: [alert("library only"), alert("shared")],
      content: {},
    };

    const merged = mergeTabs(sampleTab, libraryTab);

    expect(merged.alerts.map((a) => a.title)).toEqual([
      "library only",
      "shared",
      "sample only",
    ]);
  });

  test("keeps the library alert when the same title differs in value", () => {
    const sampleTab = {
      alerts: [{ ...alert("metric"), formatted_value: "10%" }],
      content: {},
    };
    const libraryTab = {
      alerts: [{ ...alert("metric"), formatted_value: "20%" }],
      content: {},
    };

    const merged = mergeTabs(sampleTab, libraryTab);

    expect(merged.alerts).toHaveLength(1);
    expect(merged.alerts[0].formatted_value).toBe("20%");
  });

  test("a more severe sample alert replaces the library alert in place", () => {
    const sampleTab = {
      alerts: [{ ...alert("metric"), formatted_value: "80%", level: "ERROR" }],
      content: {},
    };
    const libraryTab = {
      alerts: [
        alert("first"),
        { ...alert("metric"), formatted_value: "40%", level: "WARN" },
        alert("last"),
      ],
      content: {},
    };

    const merged = mergeTabs(sampleTab, libraryTab);

    expect(merged.alerts.map((a) => a.title)).toEqual([
      "first",
      "metric",
      "last",
    ]);
    expect(merged.alerts[1]).toMatchObject({
      formatted_value: "80%",
      level: "ERROR",
    });
  });

  test("a less severe sample alert does not replace the library alert", () => {
    const sampleTab = {
      alerts: [{ ...alert("metric"), formatted_value: "10%", level: "INFO" }],
      content: {},
    };
    const libraryTab = {
      alerts: [{ ...alert("metric"), formatted_value: "40%", level: "WARN" }],
      content: {},
    };

    const merged = mergeTabs(sampleTab, libraryTab);

    expect(merged.alerts).toHaveLength(1);
    expect(merged.alerts[0]).toMatchObject({ level: "WARN" });
  });

  test("does not collapse repeated alerts within one tab", () => {
    const sampleTab = { alerts: [alert("twice"), alert("twice")], content: {} };
    const libraryTab = {
      alerts: [] as ReturnType<typeof alert>[],
      content: {},
    };

    expect(mergeTabs(sampleTab, libraryTab).alerts).toHaveLength(2);
  });

  test("keeps sample alerts when the library tab has none", () => {
    const sampleTab = { alerts: [alert("sample")], content: {} };
    const libraryTab = {
      alerts: [] as ReturnType<typeof alert>[],
      content: {},
    };

    expect(mergeTabs(sampleTab, libraryTab).alerts).toHaveLength(1);
  });

  test("keeps the other tab's content and alerts when one is missing", () => {
    const libraryTab = { alerts: [alert("library")], content: { a: 1 } };

    expect(mergeTabs(undefined, libraryTab)).toEqual(libraryTab);
  });

  test("stays empty when the tab is missing from both", () => {
    expect(mergeTabs(undefined, undefined)).toEqual({});
  });

  test("does not mutate its inputs", () => {
    const sampleTab = { alerts: [alert("sample")] };
    const libraryTab = { alerts: [alert("library")] };

    mergeTabs(sampleTab, libraryTab);

    expect(sampleTab.alerts).toHaveLength(1);
    expect(libraryTab.alerts).toHaveLength(1);
  });
});
