/* Self-contained run summary scripts (inlined into report.html.j2). */

const select = document.querySelector('.sample-select select');
if (select) {
	const sync = () => {
		for (const el of document.querySelectorAll('[data-sample]')) {
			el.hidden = el.dataset.sample !== select.value;
		}
	};
	select.addEventListener('change', sync);
	sync();
}

const toTsvCell = (value) => value.replace(/[\t\r\n]+/g, ' ');

const downloadTableTsv = (table, filename) => {
	const lines = Array.from(table.querySelectorAll('tr'), (row) =>
		Array.from(row.querySelectorAll('th, td'), (cell) => toTsvCell(cell.textContent)).join('\t')
	);
	const blob = new Blob([`${lines.join('\n')}\n`], { type: 'text/tab-separated-values;charset=utf-8' });
	const url = URL.createObjectURL(blob);
	const link = document.createElement('a');
	link.href = url;
	link.download = filename;
	document.body.appendChild(link);
	link.click();
	link.remove();
	setTimeout(() => URL.revokeObjectURL(url), 1000);
};

for (const button of document.querySelectorAll('[data-download-tsv]')) {
	button.addEventListener('click', () => {
		const table = button.closest('.table-block')?.querySelector('table');
		if (table) downloadTableTsv(table, button.dataset.downloadTsv);
	});
}

const copyToClipboard = async (text) => {
	if (navigator.clipboard && window.isSecureContext) {
		try {
			await navigator.clipboard.writeText(text);
			return true;
		} catch {
			// Fall back to textarea copy below.
		}
	}
	const area = document.createElement('textarea');
	area.value = text;
	area.setAttribute('readonly', '');
	area.style.position = 'fixed';
	area.style.opacity = '0';
	document.body.appendChild(area);
	area.select();
	let copied = false;
	try {
		copied = document.execCommand('copy');
	} finally {
		area.remove();
	}
	return copied;
};

for (const button of document.querySelectorAll('[data-copy-block]')) {
	let resetTimer;
	button.addEventListener('click', async () => {
		const code = button.closest('.config-row')?.querySelector('pre code');
		if (!code) return;
		const copied = await copyToClipboard(code.textContent);
		clearTimeout(resetTimer);
		button.textContent = copied ? 'Copied' : 'Copy failed';
		button.classList.toggle('is-copied', copied);
		resetTimer = setTimeout(() => {
			button.textContent = 'Copy';
			button.classList.remove('is-copied');
		}, 1500);
	});
}
