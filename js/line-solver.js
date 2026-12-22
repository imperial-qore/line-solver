/* Global scripts for LINE website */
document.addEventListener('DOMContentLoaded', function() {
    var order = ['python', 'matlab', 'java', 'cpp', 'r'];
    var preferredLang = null;
    try {
        preferredLang = localStorage.getItem('line_preferred_lang');
    } catch (e) {}

    // 1. Canonicalize language tab & panel order: Python, MATLAB, Java, C++, R
    document.querySelectorAll('.example-section').forEach(function(section) {
        var container = section.querySelector('.language-tabs');
        if (!container) return;

        var tabs = Array.prototype.slice.call(container.querySelectorAll('.language-tab'));
        var isStandardLangGroup = tabs.some(function(t) {
            return order.indexOf(t.getAttribute('data-lang')) !== -1;
        });

        if (isStandardLangGroup) {
            tabs.sort(function(a, b) {
                var ia = order.indexOf(a.getAttribute('data-lang'));
                var ib = order.indexOf(b.getAttribute('data-lang'));
                return (ia === -1 ? 99 : ia) - (ib === -1 ? 99 : ib);
            });
            tabs.forEach(function(t) { container.appendChild(t); });

            var contents = Array.prototype.slice.call(section.querySelectorAll('.language-content'));
            contents.sort(function(a, b) {
                var ia = order.indexOf(a.getAttribute('data-lang'));
                var ib = order.indexOf(b.getAttribute('data-lang'));
                return (ia === -1 ? 99 : ia) - (ib === -1 ? 99 : ib);
            });
            contents.forEach(function(c) { section.appendChild(c); });

            // Activate preferred language (or default to first tab, i.e. Python)
            var targetLang = (preferredLang && tabs.some(function(t) { return t.getAttribute('data-lang') === preferredLang; }))
                ? preferredLang
                : (tabs[0] ? tabs[0].getAttribute('data-lang') : null);

            if (targetLang) {
                tabs.forEach(function(t) {
                    t.classList.toggle('active', t.getAttribute('data-lang') === targetLang);
                });
                contents.forEach(function(c) {
                    c.classList.toggle('active', c.getAttribute('data-lang') === targetLang);
                });
            }
        }
    });

    // 2. Centralized language tab click handling with global sync & localStorage persistence
    document.querySelectorAll('.language-tab').forEach(function(tab) {
        tab.addEventListener('click', function() {
            var lang = this.getAttribute('data-lang');
            var section = this.closest('.example-section');
            if (!section) return;

            if (order.indexOf(lang) !== -1) {
                try {
                    localStorage.setItem('line_preferred_lang', lang);
                } catch (e) {}

                // Synchronize all standard language sections on the page that have this language tab
                document.querySelectorAll('.example-section').forEach(function(sec) {
                    var matchingTab = sec.querySelector('.language-tab[data-lang="' + lang + '"]');
                    var matchingContent = sec.querySelector('.language-content[data-lang="' + lang + '"]');
                    if (matchingTab && matchingContent) {
                        sec.querySelectorAll('.language-tab').forEach(function(t) { t.classList.remove('active'); });
                        sec.querySelectorAll('.language-content').forEach(function(c) { c.classList.remove('active'); });
                        matchingTab.classList.add('active');
                        matchingContent.classList.add('active');
                    }
                });
            } else {
                // Non-standard tab group (e.g. Shell / Docker / cURL) — switch locally within section
                section.querySelectorAll('.language-tab').forEach(function(t) { t.classList.remove('active'); });
                section.querySelectorAll('.language-content').forEach(function(c) { c.classList.remove('active'); });
                this.classList.add('active');
                var content = section.querySelector('.language-content[data-lang="' + lang + '"]');
                if (content) content.classList.add('active');
            }
        });
    });

    // 3. Mobile menu toggle injection & handling
    var header = document.getElementById('header');
    var sidebar = document.getElementById('sidebar');
    if (header && sidebar && !header.querySelector('.mobile-menu-toggle')) {
        var btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'mobile-menu-toggle';
        btn.setAttribute('aria-expanded', 'false');
        btn.setAttribute('aria-controls', 'sidebar');
        btn.innerHTML = '&#9776; Menu';
        btn.addEventListener('click', function() {
            var isOpen = sidebar.classList.toggle('mobile-open');
            btn.setAttribute('aria-expanded', isOpen ? 'true' : 'false');
            btn.innerHTML = isOpen ? '&#10005; Close' : '&#9776; Menu';
        });
        header.insertBefore(btn, header.firstChild);

        // Close mobile menu when a sidebar nav link is clicked
        sidebar.querySelectorAll('a').forEach(function(link) {
            link.addEventListener('click', function() {
                if (window.innerWidth <= 900 && sidebar.classList.contains('mobile-open')) {
                    sidebar.classList.remove('mobile-open');
                    btn.setAttribute('aria-expanded', 'false');
                    btn.innerHTML = '&#9776; Menu';
                }
            });
        });
    }

    // 4. Tutorial Jump Select handler
    document.querySelectorAll('.tutorial-select').forEach(function(sel) {
        sel.addEventListener('change', function() {
            if (this.value) {
                window.location.href = this.value;
            }
        });
    });
});

// Global copyCode helper (used by inline onclick="copyCode(this)")
function copyCode(button) {
    var wrapper = button.closest('.code-block-wrapper');
    var codeBlock = wrapper ? wrapper.querySelector('code') : null;
    if (!codeBlock) return;
    var text = codeBlock.textContent;
    if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(function() {
            button.textContent = 'Copied!';
            button.classList.add('copied');
            setTimeout(function() {
                button.textContent = 'Copy';
                button.classList.remove('copied');
            }, 2000);
        });
    }
}
