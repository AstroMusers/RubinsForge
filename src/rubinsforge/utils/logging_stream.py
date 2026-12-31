"""Line-buffered logging and runtime formatting helpers."""


def split_elapsed_seconds(total_seconds):
    """Split elapsed seconds using the existing integer and remainder conventions."""
    return (int(total_seconds // 3600), int((total_seconds % 3600) // 60), total_seconds % 60)


def format_wall_clock(instant):
    """Format the supplied datetime without changing its time zone."""
    return instant.strftime('%Y-%m-%d %H:%M:%S')


def format_utc_clock(clock):
    """Format the supplied clock's current time in UTC."""
    return clock.strftime('%Y-%m-%d %H:%M:%S', clock.gmtime(clock.time()))


class StreamToLogger:
    """Collect text writes into complete log lines, flushing partial lines on demand."""

    def __init__(self, logger, log_level):
        self.logger = logger
        self.log_level = log_level
        self.linebuf = ''

    def write(self, buf):
        self.linebuf += buf
        while '\n' in self.linebuf:
            line, self.linebuf = self.linebuf.split('\n', 1)
            self.logger.log(self.log_level, line.rstrip('\r'))
        return len(buf)

    def flush(self):
        if self.linebuf:
            line, self.linebuf = self.linebuf, ''
            self.logger.log(self.log_level, line.rstrip('\r'))
