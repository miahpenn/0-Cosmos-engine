"""Validate the guest's serial result and QEMU shutdown event."""
import re

GOOD_SHA256 = '3064068284d6f2bfb4711dc2f6209652a7dfceed01ca7732e633c50aea6b57e2'
MAX_SERIAL_BYTES = 1024 * 1024


def verify_guest_result(serial, nonce, shutdowns, exit_code):
    if not re.fullmatch('[a-f0-9]{32}', nonce):
        raise ValueError('invalid guest nonce')
    if len(serial) > MAX_SERIAL_BYTES:
        raise ValueError('serial transcript exceeds evidence limit')
    expected = f'NV1K_GUEST {nonce} 1048576 {GOOD_SHA256}'.encode('ascii')
    observed = [line for line in serial.splitlines() if line.startswith(b'NV1K_GUEST')]
    if observed != [expected]:
        raise ValueError('missing or invalid guest serial result')
    if exit_code != 0 or len(shutdowns) != 1:
        raise ValueError('missing clean QEMU exit')
    data = shutdowns[0].get('data', {})
    if data.get('guest') is not True or data.get('reason') != 'guest-shutdown':
        raise ValueError('shutdown did not originate in the guest')
    return expected.decode('ascii')


class GuestEvents:
    """Track QMP events across the resume reply and shutdown drain."""

    def __init__(self):
        self.released = False
        self.events = []
        self.shutdowns = []

    def observe(self, event, *, paused_quit=False):
        name = event['event']
        if name in ('RESUME', 'SHUTDOWN') and not self.released:
            data = event.get('data', {})
            if not (paused_quit and name == 'SHUTDOWN' and not self.shutdowns
                    and data.get('guest') is False and data.get('reason') == 'host-qmp-quit'):
                raise ValueError('guest lifecycle event before release')
        if name == 'RESUME' and 'RESUME' in self.events:
            raise ValueError('duplicate guest resume')
        self.events.append(name)
        if name == 'SHUTDOWN':
            self.shutdowns.append(event)
