import React from "react";

import InfoCircle from "../../shared/websummary/components/icons/InfoCircle";

export const SENTIRA_URL = "https://cloud.10xgenomics.com/";

/**
 * Page-level promotion for Sentira Single Cell. Always shown, above the
 * summary content; it has no dismiss or expiry state.
 */
const SentiraBanner = () => {
  return (
    <aside className={"page-banner"} data-test={"sentira-banner"}>
      <InfoCircle />
      <p>
        Explore this data further with{" "}
        <a href={SENTIRA_URL} rel={"noopener noreferrer"} target={"_blank"}>
          Sentira Single Cell
        </a>
        , our AI-powered analysis software. Ask questions about your Chromium
        data and get documented, reproducible results.
      </p>
    </aside>
  );
};

export default SentiraBanner;
