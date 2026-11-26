package collector

import (
	"context"
	"encoding/json"

	"github.com/10XDev/cellranger/lib/go/telemetry/converter"
)

// stdinExtractor evaluates a filter against the document that the caller
// passed to the collector on standard input, as if it were a file.
//
// It exists for data that the wrapper has in hand but that cannot be found by
// the collector on disk, e.g. a config the user supplied as a remote path.
// It reads as null if no document was passed.
//
// All of the stdin extractors in a group share one sink, so the document is
// read, and converted by each distinct converter, only once.
type stdinExtractor struct {
	simpleExtractor
	filter FileFilter
	conv   converter.Converter
}

// MakeStdin returns an extractor which reads from the document passed on
// standard input.
func MakeStdin(conv converter.Converter, filter FileFilter) ValueExtractor {
	validateFilterType(filter)
	return &stdinExtractor{
		filter: filter,
		conv:   conv,
	}
}

func (e *stdinExtractor) MarshalJSON() ([]byte, error) {
	b, err := json.Marshal(struct {
		Filter FileFilter          `json:"filter"`
		Conv   converter.Converter `json:"converter,omitempty"`
		Stdin  bool                `json:"stdin"`
	}{
		Filter: e.filter,
		Conv:   e.conv,
		Stdin:  true,
	})
	if err != nil {
		return nil, err
	}
	return append(append([]byte(`{"file_content":`), b...), '}'), nil
}

// Start implements ValueExtractor.
func (e *stdinExtractor) Start(_ context.Context, vc ValueContext,
	fc *FileContext, result chan<- any) {
	fc.stdinSink(vc.Stdin).subscribe(e.filter, e.conv, result)
}

// readStdin gets the document passed on stdin and hands it to the listeners.
// Getting it may block until the caller closes stdin, so this must not be
// called synchronously from a metric's Start.
func readStdin(ctx context.Context, sink *fileSink, get func() []byte) {
	content := get()
	if len(content) == 0 || ctx.Err() != nil {
		sink.close()
		return
	}
	sink.notifyContent(ctx, content)
}
