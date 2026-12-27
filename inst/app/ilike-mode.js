// Highlighting of the ilike language for the Ace editor (used by ilike_app()).
(function() {
  function define() {
    if (typeof ace === "undefined" || !ace.define) return false;
    ace.define("ace/mode/ilike", ["require", "exports", "module", "ace/lib/oop", "ace/mode/text",
                                  "ace/mode/text_highlight_rules"], function(require, exports, module) {
      var oop = require("ace/lib/oop");
      var TextMode = require("ace/mode/text").Mode;
      var TextRules = require("ace/mode/text_highlight_rules").TextHighlightRules;
      var Rules = function() {
        this.$rules = {
          start: [
            {token: "comment", regex: "\\/\\/.*$"},
            {token: "comment", regex: "\\/\\*", next: "comment"},
            {token: "string", regex: '"(?:[^"\\\\]|\\\\.)*"'},
            {token: "keyword", regex: "\\b(?:import|constants|data|parameters|model|algorithm|cpp|r|py|jl)(?=\\s*(?:[A-Za-z_]\\w*\\s*)?\\{)"},
            {token: "keyword", regex: "\\b(?:for|in|if|else|prior|factor|move|integrate|with|return)\\b"},
            {token: "storage.type", regex: "\\b(?:int|real|vector|matrix|double|bool|void|const)\\b"},
            {token: "constant.language", regex: "\\b(?:true|false|TRUE|FALSE)\\b"},
            {token: "constant.numeric", regex: "\\b\\d+(?:\\.\\d*)?(?:[eE][+-]?\\d+)?\\b"},
            {token: "support.function", regex: "[A-Za-z_][\\w]*(?=\\s*\\()"},
            {token: "keyword.operator", regex: "~|<-|\\+=|="}
          ],
          comment: [
            {token: "comment", regex: ".*?\\*\\/", next: "start"},
            {defaultToken: "comment"}
          ]
        };
      };
      oop.inherits(Rules, TextRules);
      var Mode = function() { this.HighlightRules = Rules; };
      oop.inherits(Mode, TextMode);
      Mode.prototype.lineCommentStart = "//";
      exports.Mode = Mode;
    });
    return true;
  }
  function start() {
    var element = document.getElementById("editor");
    if (!element || !element.classList.contains("ace_editor") || !define()) {
      setTimeout(start, 100);
      return;
    }
    ace.edit(element).session.setMode("ace/mode/ilike");
  }
  document.addEventListener("DOMContentLoaded", start);
})();
